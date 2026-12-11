__author__ = "Jonas Almlöf"
__copyright__ = "Copyright 2026, Jonas Almlöf"
__email__ = "jonas.almlof@scilifelab.uu.se"
__license__ = "GPL-3"


rule jumblecnv_count:
    input:
        bam=lambda wildcards: get_units(units, wildcards)[0].bam,
        bai=lambda wildcards: "%s.bai" % get_units(units, wildcards)[0].bam,
    output:
        counts=temp("references/jumblecnv_count/{sample}_{type}.bam.counts.RDS"),
    params:
        bed=config.get("reference", {}).get("design_bed", ""),
        counts_tmp=lambda wildcards, input, output: os.path.join(
            os.path.dirname(output.counts), "%s.counts.RDS" % os.path.basename(input.bam)
        ),
        extra=config.get("jumblecnv_count", {}).get("extra", ""),
    log:
        "references/jumblecnv_count/{sample}_{type}.bam.counts.RDS.output.log",
    benchmark:
        repeat(
            "references/jumblecnv_count/{sample}_{type}.bam.counts.RDS.output.benchmark.tsv",
            config.get("jumblecnv_count", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("jumblecnv_count", {}).get("threads", config["default_resources"]["threads"])
    resources:
        mem_mb=config.get("jumblecnv_count", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("jumblecnv_count", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("jumblecnv_count", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("jumblecnv_count", {}).get("threads", config["default_resources"]["threads"]),
        time=config.get("jumblecnv_count", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("jumblecnv_count", {}).get("container", config["default_container"])
    message:
        "{rule}: count reads in the bins of the design bed file in {input.bam} with JumbleCNV"
    shell:
        "(Rscript /JumbleCNV/jumble-count.R "
        "-t {params.bed} "
        "-b {input.bam} "
        "-o $(dirname {output.counts}) "
        "{params.extra} && "
        'if [ "{params.counts_tmp}" != "{output.counts}" ]; then mv {params.counts_tmp} {output.counts}; fi) &> {log}'


rule jumblecnv_reference:
    input:
        count_files=get_counts(samples, units, rule="jumblecnv_count"),
    output:
        PoN="references/jumblecnv_reference/%s.reference.RDS" % config.get("reference", {}).get("design_bed", "").split("/")[-1],
    params:
        annotation=config.get("jumblecnv_reference", {}).get("annotation", "biomart"),
        extra=config.get("jumblecnv_reference", {}).get("extra", ""),
        input_dir="references/jumblecnv_reference/count_files",
    log:
        "references/jumblecnv_reference/%s.reference.RDS.output.log"
        % config.get("reference", {}).get("design_bed", "").split("/")[-1],
    benchmark:
        repeat(
            "references/jumblecnv_reference/%s.reference.RDS.output.benchmark.tsv"
            % config.get("reference", {}).get("design_bed", "").split("/")[-1],
            config.get("jumblecnv_reference", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("jumblecnv_reference", {}).get("threads", config["default_resources"]["threads"])
    resources:
        mem_mb=config.get("jumblecnv_reference", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("jumblecnv_reference", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("jumblecnv_reference", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("jumblecnv_reference", {}).get("threads", config["default_resources"]["threads"]),
        time=config.get("jumblecnv_reference", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("jumblecnv_reference", {}).get("container", config["default_container"])
    message:
        "{rule}: from JumbleCNV count files make a reference {output.PoN}"
    shell:
        "(rm -rf {params.input_dir} && "
        "mkdir -p {params.input_dir} && "
        "ln -sr {input.count_files} {params.input_dir}/ && "
        "Rscript /JumbleCNV/jumble-reference.R "
        "-i {params.input_dir} "
        "-a {params.annotation} "
        "-o {output.PoN} "
        "{params.extra}) &> {log}"
