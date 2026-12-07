def run(hops):
    return {
        "report": f"{OUT}/{{genome}}/{{assembly_type}}/eris/h{hops}_report.tsv",
        "cds": f"{OUT}/{{genome}}/{{assembly_type}}/eris/h{hops}_cds.fna",
        "assembly_gff": f"{OUT}/{{genome}}/{{assembly_type}}/eris/h{hops}_assembly.gff",
        "loci": f"{OUT}/{{genome}}/{{assembly_type}}/eris/h{hops}_loci.fasta",
    }


SCORED, REACH = run(config["hops"]), run(config["reach_hops"])
TABLES = ("metrics.tsv", "details.tsv", "relations.tsv", "side_confusion.tsv", "distance_confusion.tsv")


rule assign:
    """The assignment score, run by default: eris's flanks against its own nearest genes."""
    input:
        report=SCORED["report"],
        reach_report=REACH["report"],
        assembly=lambda wc: sample(wc).assembly,
        assembly_gff=SCORED["assembly_gff"],
        loci=SCORED["loci"],
        reference=lambda wc: sample(wc).reference,
        is_bed=lambda wc: sample(wc).is_bed,
        groups=rules.clone_eris.output.groups,
    output:
        multiext(OUT + "/{genome}/{assembly_type}/assignment/", *TABLES),
    params:
        outdir=OUT + "/{genome}/{assembly_type}/assignment",
    log:
        OUT + "/{genome}/{assembly_type}/assignment/assign.log",
    shell:
        "erisval assign --report {input.report} --reach-report {input.reach_report}"
        " --assembly {input.assembly} --assembly-gff {input.assembly_gff} --loci-fasta {input.loci}"
        " --reference {input.reference} --is-bed {input.is_bed} --groups {input.groups} -o {params.outdir}"
        " --label genome={wildcards.genome} --label assembly_type={wildcards.assembly_type} 2> {log}"


rule score:
    """The curated score, optional (`curated: true`): eris's flanks against the curated truth relations."""
    input:
        report=SCORED["report"],
        cds=SCORED["cds"],
        reach_report=REACH["report"],
        reach_cds=REACH["cds"],
        assembly=lambda wc: sample(wc).assembly,
        assembly_gff=SCORED["assembly_gff"],
        reference=lambda wc: sample(wc).reference,
        truth=lambda wc: sample(wc).truth,
        groups=rules.clone_eris.output.groups,
    output:
        multiext(OUT + "/{genome}/{assembly_type}/", *TABLES),
    params:
        outdir=OUT + "/{genome}/{assembly_type}",
        replicons=lambda wc: f"--replicons {sample(wc).replicons}" if sample(wc).replicons else "",
        thresholds=" ".join(f"--{k.replace('_', '-')} {config[k]}"
                            for k in ("min_overlap", "near", "min_identity", "min_cds_coverage")),
    log:
        OUT + "/{genome}/{assembly_type}/score.log",
    shell:
        "erisval score --report {input.report} --cds {input.cds}"
        " --assembly {input.assembly} --assembly-gff {input.assembly_gff}"
        " --reach-report {input.reach_report} --reach-cds {input.reach_cds}"
        " --reference {input.reference} --truth {input.truth} --groups {input.groups} {params.replicons}"
        " {params.thresholds} -o {params.outdir}"
        " --label genome={wildcards.genome} --label assembly_type={wildcards.assembly_type} 2> {log}"


rule combine_assignment:
    input:
        lambda wc: [f"{OUT}/{g}/{a}/assignment/{wc.table}.tsv" for g, a in SAMPLES.index],
    output:
        OUT + "/assignment/{table,metrics|details}.tsv",
    shell:
        "erisval combine -o {output} {input}"


rule combine:
    input:
        lambda wc: [f"{OUT}/{g}/{a}/{wc.table}.tsv" for g, a in SAMPLES.index],
    output:
        OUT + "/{table,metrics|details}.tsv",
    shell:
        "erisval combine -o {output} {input}"
