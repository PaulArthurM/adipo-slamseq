"""Analysis after native fastq2EZbakR processing."""
CB = "work/upstream/results/cB/cB.csv.gz"
GTF = "work/upstream/annotations/annotated_threepUTR_annotation.gtf"
SHARED = ["config/samples.tsv", "work/parameters.tsv", "workflow/common.R",
          "work/R/.info", "pixi.lock"]
GENES = ["counts", "mutation_rates", "library_qc", "calibration_qc", "fractions",
         "fractions_adjusted", "kinetics", "kinetics_adjusted", "kinetic_support",
         "dropout", "provenance"]
MODELS = ["normalized", "abundance_overall", "abundance", "stability_support",
          "stability", "stability_overall", "reference_shifts", "paired_changes"]
APA = ["apa_qc", "apa_features", "terminal_counts", "terminal_usage", "apa"]


rule all:
    input:
        "results/report.html",
        "results/integrated.tsv",
        "results/session.txt", "results/overview.svg", "results/diagnostics.tsv",


rule native_build:
    input:
        "work/EZbakR.tar.gz", "workflow/ezbakr_build.py", "workflow/ezbakr-factr.diff",
        "config/pipeline.yaml", "pixi.lock", "work/R/.info"
    output:
        directory("work/R-native")
    resources: mem_mb=8000
    shell:
        "python workflow/ezbakr_build.py {input[0]:q} {output:q}"


rule genes:
    input:
        CB, "workflow/genes.R", "workflow/native_kinetics.R", "work/R-native", SHARED,
    output:
        expand("results/{name}.tsv", name=GENES),
    threads: 4
    resources: mem_mb=200000
    shell:
        "Rscript workflow/genes.R {input[0]:q}"


rule models:
    input:
        "results/counts.tsv", "results/kinetics.tsv", "workflow/models.R", SHARED,
    output:
        expand("results/{name}.tsv", name=MODELS),
    threads: 4
    resources: mem_mb=96000
    shell:
        "Rscript workflow/models.R"


rule apa:
    input:
        CB, GTF, "workflow/apa.R", SHARED,
    output:
        expand("results/{name}.tsv", name=APA),
    threads: 4
    resources: mem_mb=200000
    shell:
        "Rscript workflow/apa.R {input[0]:q} {input[1]:q}"


rule report:
    input:
        expand("results/{name}.tsv", name=GENES+MODELS+APA),
        "workflow/report.R", SHARED,
    output:
        "results/report.html", "results/integrated.tsv", "results/session.txt", "results/overview.svg", "results/diagnostics.tsv",
    threads: 4
    shell:
        "Rscript workflow/report.R"
