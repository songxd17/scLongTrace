rule germline_background_filtering:
    input:
        summary=sample_summary
    output:
        tsv=f"{candidate_dir}/{{sample}}.candidate_somatic_variants.tsv",
        vcf=f"{candidate_dir}/{{sample}}.candidate_somatic_variants.vcf"
    params:
        sc_vcf=lambda wc: sample_field(wc.sample, "MAS_base_vcf"),
        blood_vcf=lambda wc: sample_field(wc.sample, "effective_blood_WGS_gvcf", sample_field(wc.sample, "blood_WGS_gvcf", "")),
        tissue_vcf=lambda wc: sample_field(wc.sample, "tissue_WGS_gvcf", ""),
        population=config["Optional"].get("population_variants", ""),
        pon=config["Optional"].get("panel_of_normals", ""),
        blacklist=config["Optional"].get("blacklist_bed", ""),
        low_complexity=config["Optional"].get("low_complexity_bed", ""),
        homopolymer=config["Optional"].get("homopolymer_bed", ""),
        segdup=config["Optional"].get("segmental_duplication_bed", ""),
        max_blood_alt=config["Filtering"]["max_blood_alt_count"],
        max_blood_vaf=config["Filtering"]["max_blood_vaf"],
        min_blood_depth=config["Filtering"].get("min_blood_depth", 0),
        max_pop_af=config["Filtering"]["max_population_af"],
        min_sc_depth=config["Filtering"]["min_sc_depth"],
        min_sc_alt=config["Filtering"]["min_sc_alt_count"],
        min_sc_vaf=config["Filtering"]["min_sc_vaf"],
        allow_multiallelic=config["Filtering"]["allow_multiallelic"]
    conda:
        "../envs/python.yaml"
    shell:
        r"""
        python workflow/scripts/germline_background_filter.py \
          --sc-vcf "{params.sc_vcf}" \
          --blood-vcf "{params.blood_vcf}" \
          --tissue-vcf "{params.tissue_vcf}" \
          --output-tsv {output.tsv} \
          --output-vcf {output.vcf} \
          --population-variants "{params.population}" \
          --panel-of-normals "{params.pon}" \
          --bed "blacklist={params.blacklist}" \
          --bed "low_complexity={params.low_complexity}" \
          --bed "homopolymer={params.homopolymer}" \
          --bed "segmental_duplication={params.segdup}" \
          --max-blood-alt-count {params.max_blood_alt} \
          --max-blood-vaf {params.max_blood_vaf} \
          --min-blood-depth {params.min_blood_depth} \
          --max-population-af {params.max_pop_af} \
          --min-sc-depth {params.min_sc_depth} \
          --min-sc-alt-count {params.min_sc_alt} \
          --min-sc-vaf {params.min_sc_vaf} \
          --allow-multiallelic {params.allow_multiallelic}
        """
