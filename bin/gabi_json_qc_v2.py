#!/usr/bin/env python
import json
import argparse

# Status constants
STATUS = {
    "PASS": "pass",
    "WARN": "warn",
    "FAIL": "fail",
    "MISSING": "missing"
}

def bracken_stats(hits):
    """Aggregate Bracken taxonomic hits by genus."""
    genus_stats = {}
    for tax in hits:
        this_taxon = tax["name"].replace('"', '')
        genus = this_taxon.split(" ")[0]
        # The Bracken results are all in quotes, so we need to clean that up and convert to percentage
        tperc = round(float(tax["fraction_total_reads"].replace('"', '')), 2)

        if genus in genus_stats:
            genus_stats[genus] += tperc
        else:
            genus_stats[genus] = tperc

    return genus_stats


def parse_json(j):
    """Parse JSON file."""
    with open(j, "r") as json_file:
        data = json.loads(json_file.read())
    return data


def check_thresholds(key, refs, query):
    """Check if query value meets reference thresholds."""
    for ref in refs:
        if key in ref:
            thresholds = sorted([float(x) for x in ref[key][0]["interval"]])
            bins = ref[key][0]["binscore"]

            # Must be smaller than this reference value
            if bins == [0, 1]:
                if query < thresholds[0]:
                    return STATUS["PASS"]
                elif query < (thresholds[0] * 1.1):
                    return STATUS["WARN"]
                else:
                    return STATUS["FAIL"]
            # Must be larger than this reference value
            elif bins == [1, 0]:
                if query > thresholds[0]:
                    return STATUS["PASS"]
                elif (query * 1.1) > thresholds[0]:
                    return STATUS["WARN"]
                else:
                    return STATUS["FAIL"]
            # Must be within this interval
            elif bins == [1, 0, 1]:
                if any(x >= query for x in thresholds) and any(x <= query for x in thresholds):
                    return STATUS["PASS"]
                elif any(x >= (query * 0.95) for x in thresholds) and any(x <= (query * 1.05) for x in thresholds):
                    return STATUS["WARN"]
                else:
                    return STATUS["FAIL"]
            # Must be within these intervals, with outlier limits
            elif bins == [2, 1, 0, 1, 2]:
                low, low_ok, high_ok, high = thresholds

                if (query >= low_ok) and (query <= high_ok):
                    return STATUS["PASS"]
                elif query < low:
                    return STATUS["FAIL"]
                elif query < low_ok:
                    return STATUS["WARN"]
                elif query > high:
                    return STATUS["FAIL"]
                elif query > high_ok:
                    return STATUS["WARN"]
            # Must be above these limits, with outlier
            elif bins == [2, 1, 0]:
                if query >= thresholds[-1]:
                    return STATUS["PASS"]
                elif query >= thresholds[0]:
                    return STATUS["WARN"]
                else:
                    return STATUS["FAIL"]
            # Must be below these values, with outlier
            elif bins == [0, 1, 2]:
                if query >= thresholds[-1]:
                    return STATUS["FAIL"]
                else:
                    return STATUS["WARN"]
            elif bins == [2, 0]:
                if query >= thresholds[-1]:
                    return STATUS["PASS"]
                else:
                    return STATUS["FAIL"]

    return STATUS["MISSING"]


def get_reference_data(ref_data, taxon):
    """Get reference data for the given taxon."""
    genus = taxon.split(" ")[0]
    
    # Build reference list - more efficient approach
    this_refs = []
    if taxon in ref_data:
        this_refs.append(ref_data[taxon])
    if genus in ref_data:
        this_refs.append(ref_data[genus])
    if "all Species" in ref_data:
        this_refs.append(ref_data["all Species"])
    
    return this_refs


def process_confindr(data, refs, qc_calls):
    """Process confindr data."""
    taxon = data["taxon"]
    this_refs = get_reference_data(refs, taxon)
    
    for platform, confindr in data["confindr"].items():
        if len(confindr) > 0:
            platform_contaminated = STATUS["MISSING"]
            contaminated = STATUS["MISSING"]

            for set_data in confindr:
                if platform_contaminated == STATUS["MISSING"]:
                    platform_contaminated = STATUS["PASS"]

                if contaminated == STATUS["MISSING"]:
                    contaminated = STATUS["PASS"]

                for read in set_data:
                    contam_type = "intra-species"

                    if read["BasesExamined"] == 0:
                        contaminated = STATUS["MISSING"]
                        qc_calls["messages"].add("No ConfindR databases for this species available, contamination check skipped.")
                        platform_contaminated = STATUS["MISSING"]
                    else:
                        if ":" in read["Genus"]:
                            contam_type = "inter-species"

                        if read["ContamStatus"] == "True":
                            contaminated = check_thresholds("NumContamSNVs", this_refs, int(read["NumContamSNVs"]))

                            if contaminated == STATUS["FAIL"]:
                                message = f"ConfindR: Contamination ({contam_type}) detected in {platform} reads {read['Sample']}"
                                qc_calls["messages"].add(message)
                            else:
                                message = f"ConfindR: Low levels of contamination ({contam_type}) detected in {platform} reads {read['Sample']}"
                                qc_calls["messages"].add(message)
                        else:
                            contaminated = STATUS["PASS"]

                        if contaminated == STATUS["FAIL"]:
                            platform_contaminated = STATUS["FAIL"]
                        elif contaminated == STATUS["WARN"] and platform_contaminated != STATUS["FAIL"]:
                            platform_contaminated = STATUS["WARN"]

            qc_calls[platform_contaminated].append(f"confindr_{platform}")


def process_fastp(data, refs, qc_calls):
    """Process fastp data."""
    if "fastp" in data:
        fastp_q30_rate = data["fastp"]["summary"]["after_filtering"]["q30_rate"]
        fastp_q30_status = check_thresholds("q30_rate_after", refs, fastp_q30_rate)
        qc_calls[fastp_q30_status].append("fastp_q30_rate")
        if fastp_q30_rate < 0.75:
            qc_calls["messages"].add("Fastp: Illumina Q30 fraction below 75%")


def process_bracken(data, refs, qc_calls):
    """Process bracken data."""
    for platform, bracken in data["bracken"].items():
        genus_stats = bracken_stats(bracken)

        # Sort abundances from high to low
        abundances = sorted(genus_stats.items(), key=lambda x: x[1], reverse=True)
        first_hit = abundances[0]
        first_hit_status = check_thresholds("read_hit1_species_fraction", refs, first_hit[1])
        first_hit_status = STATUS["WARN"] if first_hit_status == STATUS["FAIL"] else first_hit_status
        qc_calls[first_hit_status].append(f"read_hit1_genus_fraction_{platform}")
        if first_hit_status == STATUS["WARN"]:
            qc_calls["messages"].add("Bracken: Read abundance of dominant genus below threshold - possible contamination issue.")

        # If there is a second genus detected
        if len(abundances) > 1:
            second_hit = abundances[1]
            second_hit_status = check_thresholds("read_hit2_genus_fraction", refs, second_hit[1])
            second_hit_status = STATUS["WARN"] if second_hit_status == STATUS["FAIL"] else second_hit_status
            qc_calls[second_hit_status].append(f"read_hit2_genus_fraction_{platform}")
        else:
            qc_calls[STATUS["MISSING"]].append(f"read_hit2_genus_fraction_{platform}")


def process_checkm(data, refs, qc_calls):
    """Process checkm data."""
    checkm_stats = data["checkm"]
    checkm_status = check_thresholds("checkm_contamination", refs, checkm_stats["Contamination"])
    qc_calls[checkm_status].append("checkm_contamination")

    if checkm_status == STATUS["FAIL"]:
        qc_calls["messages"].add("CheckM: Assembly contains predicted contamination above threshold.")


def process_taxonkit(data, refs, qc_calls):
    """Process taxonkit data."""
    taxonkit_genus = sorted(data["taxonkit"]["genus"], key=lambda d: d['fraction'], reverse=True)
    first_genus = taxonkit_genus[0]
    contig_first_genus_fraction = float(first_genus["fraction"])
    taxonkit_genus_status = check_thresholds("contig_hit1_genus_fraction", refs, contig_first_genus_fraction)
    qc_calls[taxonkit_genus_status].append("taxonkit_genus_fraction")

    if taxonkit_genus_status == STATUS["FAIL"]:
        qc_calls["messages"].add("Taxonkit: Majority genus fraction below threshold.")


def process_quast(data, refs, qc_calls):
    """Process quast data."""
    # Assembly checkM
    assembly = int(data["quast"]["Total length"])
    assembly_status = check_thresholds("Total length", refs, assembly)
    qc_calls[assembly_status].append("quast_assembly")
    if assembly_status == STATUS["FAIL"]:
        qc_calls["messages"].add("Quast: Size of the assembly outside of reference range")
    elif assembly_status == STATUS["WARN"]:
        qc_calls["messages"].add("Quast: Size of the assembly slightly outside of reference range")

    contigs = int(data["quast"]["# contigs"])
    contigs_status = check_thresholds("# contigs (>= 0 bp)", refs, contigs)
    qc_calls[contigs_status].append("quast_contigs")
    if contigs_status == STATUS["WARN"]:
        qc_calls["messages"].add("Quast: Number of contigs slightly outside of reference range")
    elif contigs_status == STATUS["FAIL"]:
        qc_calls["messages"].add("Quast: Number of contigs well outside of reference range")

    n50_status = check_thresholds("N50", refs, int(data["quast"]["N50"]))
    qc_calls[n50_status].append("quast_n50")
    if n50_status == STATUS["WARN"]:
        qc_calls["messages"].add("Quast: N50 of this assembly slightly outside of reference range")
    elif n50_status == STATUS["FAIL"]:
        qc_calls["messages"].add("Quast: N50 of this assembly well outside of reference range")

    gc_status = check_thresholds("GC (%)", refs, float(data["quast"]["GC (%)"]))
    qc_calls[gc_status].append("quast_gc")
    if gc_status == STATUS["WARN"]:
        qc_calls["messages"].add("Quast: GC value of this assembly slightly outside of reference range")
    elif gc_status == STATUS["FAIL"]:
        qc_calls["messages"].add("Quast: GC value of this assembly well outside of reference range")

    duplication_status = check_thresholds("Duplication ratio", refs, data["quast"]["Duplication ratio"])
    qc_calls[duplication_status].append("quast_duplication")
    if duplication_status == STATUS["WARN"]:
        qc_calls["messages"].add("Quast: Duplication ratio of assembly slightly outside of reference range")
    elif duplication_status == STATUS["FAIL"]:
        qc_calls["messages"].add("Quast: Duplication ratio of this assembly well outside of reference range")


def process_busco(data, refs, qc_calls):
    """Process busco data."""
    if "busco" in data:
        busco = data["busco"]
        busco_total = int(busco["dataset_total_buscos"])
        busco_completeness = round(((int(busco["C"])) / int(busco_total)), 2)
        busco_completeness_status = check_thresholds("busco_single", refs, busco_completeness)
        qc_calls[busco_completeness_status].append("busco_completeness")
        if busco_completeness_status == STATUS["WARN"]:
            qc_calls["messages"].add("Busco: Assembly may be incomplete")
        elif busco_completeness_status == STATUS["FAIL"]:
            qc_calls["messages"].add("Busco: Assembly likely incomplete")

        busco_duplicates = round((int(busco["D"]) / busco_total), 2)
        busco_duplicates_status = check_thresholds("busco_duplicates", refs, busco_duplicates)
        qc_calls[busco_duplicates_status].append("busco_duplicates")
        if busco_duplicates_status == STATUS["WARN"]:
            qc_calls["messages"].add("Busco: Assembly contains some duplications")
        elif busco_duplicates_status == STATUS["FAIL"]:
            qc_calls["messages"].add("Busco: Assembly contains many duplications")


def process_mosdepth(data, refs, qc_calls):
    """Process mosdepth data."""
    # mosdepth total
    for platform, pdata in data["mosdepth"].items():
        coverage = float(pdata["mean"])
        coverage_status = check_thresholds("assembly_coverageDepth", refs, coverage)
        qc_calls[coverage_status].append(f"coverage_{platform}_mean")

        if coverage_status == STATUS["FAIL"]:
            qc_calls["messages"].add(f"Mosdepth: {platform} coverage below threshold!")
        elif coverage_status == STATUS["WARN"]:
            qc_calls["messages"].add(f"Mosdepth: {platform} coverage below threshold!")

    # mosdepth global
    for platform, pdata in data["mosdepth_global"].items():
        coverage_status = STATUS["MISSING"]
        if "40" in pdata:
            coverage = pdata["40"]
            if coverage < 90:
                coverage_status = STATUS["WARN"]
                qc_calls["messages"].add(f"Mosdepth: Less than 90% of assembly coveraged at 40X by {platform} reads - this may be too low")
            elif coverage < 50:
                coverage_status = STATUS["FAIL"]
                qc_calls["messages"].add(f"Mosdepth: Less than 50% of assembly coveraged at 40X by {platform} reads - this is likely too low")
            else:
                coverage_status = STATUS["PASS"]
        qc_calls[coverage_status].append(f"coverage_{platform}_40x")


def set_overall_qc_call(qc_calls):
    """Set overall QC call based on individual results."""
    # Set overall QC call
    qc_calls["call"] = STATUS["MISSING"]

    fail_categories = [
        "confindr_illumina", 
        "quast_contigs", 
        "coverage_total_mean", 
        "read_hit1_species_fraction_ILLUMINA", 
        "read_hit1_species_fraction_NANOPORE", 
        "taxonkit_genus_fraction"
    ]

    # overall qc ruling
    for category in fail_categories:
        if category in qc_calls["fail"]:
            qc_calls["call"] = STATUS["FAIL"]

    if qc_calls["call"] != STATUS["FAIL"]:
        if len(qc_calls["warn"]) > 0:
            qc_calls["call"] = STATUS["WARN"]
        else:
            qc_calls["call"] = STATUS["PASS"]


def main(input_path, refs_path, output_path):
    """Main QC function."""
    qc_calls = {"fail": [], "warn": [], "pass": [], "missing": [], "messages": set()}

    data = parse_json(input_path)
    ref_data = parse_json(refs_path)["thresholds"]

    taxon = data["taxon"]
    
    # Get references for this taxon
    this_refs = get_reference_data(ref_data, taxon)

    # Process all components
    process_confindr(data, ref_data, qc_calls)
    process_fastp(data, this_refs, qc_calls)
    process_bracken(data, this_refs, qc_calls)
    process_checkm(data, this_refs, qc_calls)
    process_taxonkit(data, this_refs, qc_calls)
    process_quast(data, this_refs, qc_calls)
    process_busco(data, this_refs, qc_calls)
    process_mosdepth(data, this_refs, qc_calls)

    data["qc"] = qc_calls

    # Set overall QC call
    set_overall_qc_call(qc_calls)

    # Convert set back to list for JSON serialization
    data["qc"]["messages"] = list(qc_calls["messages"])

    with open(output_path, "w") as fo:
        json.dump(data, fo, indent=4, sort_keys=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Script options")
    parser.add_argument("--input", "-i")
    parser.add_argument("--refs", "-r")
    parser.add_argument("--output", "-o")

    args = parser.parse_args()
    main(args.input, args.refs, args.output)
