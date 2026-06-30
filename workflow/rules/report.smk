rule build_cohort_report:
    input:
        summary=sample_summary,
        counts=summary_counts,
        traceable=cohort_traceable_isoforms
    output:
        cohort_report
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/build_simple_report.py \
          --sample-summary {input.summary} \
          --summary-counts {input.counts} \
          --traceable-isoforms {input.traceable} \
          --output {output}
        """
