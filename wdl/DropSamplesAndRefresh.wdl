version 1.0

import "SubsetVcfBySamples.wdl" as subset
import "SanitizeHeader.wdl" as sanitize
import "AnnotateVcf.wdl" as anno
import "GetVcfStats.wdl" as stats
import "MainVcfQc.wdl" as qc
import "ApplyNCRAndRefArtifactFilters.wdl" as ncr
import "TasksMakeCohortVcf.wdl" as tasks
import "CollectQcVcfWide.wdl" as collect

workflow DropSamplesAndRefresh {
  input {
    Array[File] vcfs
    File? related_samples
    String prefix

    File primary_contigs_list
    File ploidy_table

    String? bcftools_preprocessing_options

    Boolean rename_vids = true

    Boolean concat_full = false

    # Subset samples
    File? keep_samples
    Boolean remove_samples = false

    # NCR
    File apply_filters_script
    Float? no_call_rate_cutoff

    # SanitizeHeader
    String? drop_fields
    File? sample_id_rename_map

    # AnnotateVcf
    File? protein_coding_gtf
    Int anno_sv_per_shard
    File ped_file
    File par_bed
    File sample_pop_assignments
    File? ref_bed
    File? ref_prefix
    Array[String]? ref_populations

    # MainVcfQc
    Boolean do_qc
    File primary_contigs_fai
    Int qc_sv_per_shard


    String sv_pipeline_docker
    String sv_base_mini_docker
    String gatk_docker

    Array[File]? NONE_ARRAY
    File? NONE_FILE
    String? NONE_STRING
  }

  Array[String] contigs = read_lines(primary_contigs_list)

  if (defined(bcftools_preprocessing_options)) {
    scatter (i in range(length(contigs))) {
      call collect.PreprocessVcf {
        input:
          vcf = vcfs[i],
          prefix = "~{prefix}.preprocess.~{i}",
          bcftools_preprocessing_options=bcftools_preprocessing_options,
          sv_base_mini_docker = sv_base_mini_docker
      }
    }
  }

  if (defined(keep_samples)) {
    call subset.SubsetVcfBySamples as DropSamples {
      input:
        vcfs=select_first([PreprocessVcf.outvcf, vcfs]),
        list_of_samples=select_first([keep_samples]),
        remove_samples=remove_samples,
        remove_private_sites=true,
        sv_base_mini_docker=sv_base_mini_docker
    }
  }


  String? cohort_id_ = if (rename_vids) then prefix else NONE_STRING

  if (defined(no_call_rate_cutoff)) {
    call ncr.ApplyNCRAndRefArtifactFilters {
      input:
        vcfs=select_first([DropSamples.vcfs_subset, PreprocessVcf.outvcf, vcfs]),
        apply_filters_script=apply_filters_script,
        primary_contigs_list=primary_contigs_list,
        prefix = "~{prefix}.ncr_and_refartifact",
        cohort_id=cohort_id_,
        ploidy_table=ploidy_table,
        sv_pipeline_docker=sv_pipeline_docker,
        sv_base_mini_docker=sv_base_mini_docker
    }
  }


  call anno.AnnotateVcf {
    input:
      vcfs=select_first([ApplyNCRAndRefArtifactFilters.filtered_vcfs, DropSamples.vcfs_subset, PreprocessVcf.outvcf, vcfs]),
      contig_list=primary_contigs_list,
      prefix=prefix,
      protein_coding_gtf=protein_coding_gtf,
      ped_file=ped_file,
      par_bed=par_bed,
      sample_pop_assignments=sample_pop_assignments,
      ref_bed=ref_bed,
      ref_prefix=ref_prefix,
      population=ref_populations,
      sv_per_shard=anno_sv_per_shard,
      gatk_docker=gatk_docker,
      sv_base_mini_docker=sv_base_mini_docker,
      sv_pipeline_docker=sv_pipeline_docker
  }

  if (defined(related_samples)) {
    call subset.SubsetVcfBySamples as SubsetToUnrelated {
      input:
        vcfs=select_first([ApplyNCRAndRefArtifactFilters.filtered_vcfs, DropSamples.vcfs_subset, PreprocessVcf.outvcf, vcfs]),
        list_of_samples=select_first([related_samples]),
        remove_samples=true,
        remove_private_sites=true,
        sv_base_mini_docker=sv_base_mini_docker
    }

    call anno.AnnotateVcf as AnnotateUnrelated {
      input:
        vcfs=SubsetToUnrelated.vcfs_subset,
        contig_list=primary_contigs_list,
        prefix="~{prefix}.unrelated",
        protein_coding_gtf=protein_coding_gtf,
        ped_file=ped_file,
        par_bed=par_bed,
        sample_pop_assignments=sample_pop_assignments,
        ref_bed=ref_bed,
        ref_prefix=ref_prefix,
        population=ref_populations,
        sv_per_shard=anno_sv_per_shard,
        gatk_docker=gatk_docker,
        sv_base_mini_docker=sv_base_mini_docker,
        sv_pipeline_docker=sv_pipeline_docker
    }

    if (defined(drop_fields) && defined(sample_id_rename_map)) {
      call sanitize.SanitizeHeader as SanitizeUnrelated {
        input:
          vcfs=AnnotateUnrelated.annotated_vcfs,
          prefix="~{prefix}.unrelated",
          drop_fields=select_first([drop_fields]),
          sample_id_rename_map=select_first([sample_id_rename_map]),
          primary_contigs_list=primary_contigs_list,
          sv_pipeline_docker=sv_pipeline_docker
      }
    }

    call tasks.ConcatVcfs as ConcatUnrelated {
      input:
        vcfs=select_first([SanitizeUnrelated.vcf_header_sanitized, AnnotateUnrelated.annotated_vcfs]),
        outfile_prefix="~{prefix}.unrelated.sites_only",
        sites_only=true,
        sv_base_mini_docker=sv_base_mini_docker
    }

    if (concat_full) {
      call tasks.ConcatVcfs as ConcatFullUnrelated {
        input:
          vcfs=select_first([SanitizeUnrelated.vcf_header_sanitized, AnnotateUnrelated.annotated_vcfs]),
          outfile_prefix="~{prefix}.unrelated.full",
          sites_only=false,
          sv_base_mini_docker=sv_base_mini_docker
      }
    }
  }

  if (defined(drop_fields) && defined(sample_id_rename_map)) {
    call sanitize.SanitizeHeader {
      input:
        vcfs=AnnotateVcf.annotated_vcfs,
        prefix=prefix,
        drop_fields=select_first([drop_fields]),
        sample_id_rename_map=select_first([sample_id_rename_map]),
        primary_contigs_list=primary_contigs_list,
        sv_pipeline_docker=sv_pipeline_docker
    }
  }

  call tasks.ConcatVcfs {
    input:
      vcfs=select_first([SanitizeHeader.vcf_header_sanitized, AnnotateVcf.annotated_vcfs]),
      outfile_prefix="~{prefix}.sites_only",
      sites_only=true,
      sv_base_mini_docker=sv_base_mini_docker
  }

  if (concat_full) {
    call tasks.ConcatVcfs as ConcatFull {
      input:
        vcfs=select_first([SanitizeHeader.vcf_header_sanitized, AnnotateVcf.annotated_vcfs]),
        outfile_prefix="~{prefix}.full",
        sites_only=false,
        sv_base_mini_docker=sv_base_mini_docker
    }
  }


  if (do_qc) {
    call stats.GetVcfStats {
      input:
        vcfs=select_first([SanitizeHeader.vcf_header_sanitized, AnnotateVcf.annotated_vcfs]),
        prefix=prefix,
        contigs_list=primary_contigs_list,
        sv_base_mini_docker=sv_base_mini_docker,
        sv_pipeline_docker=sv_pipeline_docker
    }

    call qc.MainVcfQc as SiteQc {
      input:
        vcfs=select_first([SanitizeHeader.vcf_header_sanitized, AnnotateVcf.annotated_vcfs]),
        bcftools_preprocessing_options="-i 'FILTER=\"PASS\" || FILTER=\"MULTIALLELIC\"'",
        prefix=prefix,
        do_per_sample_qc=false,
        samples_per_shard=600,
        random_seed=9,
        sv_per_shard=qc_sv_per_shard,
        primary_contigs_fai=primary_contigs_fai,
        sv_per_shard=qc_sv_per_shard,
        sv_base_mini_docker=sv_base_mini_docker,
        sv_pipeline_docker=sv_pipeline_docker,
        sv_pipeline_qc_docker=sv_pipeline_docker
    }

    if (defined(related_samples)) {
      call qc.MainVcfQc as UnrelatedQc {
        input:
          vcfs=select_first([SanitizeUnrelated.vcf_header_sanitized, AnnotateUnrelated.annotated_vcfs]),
          bcftools_preprocessing_options="-i 'FILTER=\"PASS\" || FILTER=\"MULTIALLELIC\"'",
          prefix="~{prefix}.unrelated",
          do_per_sample_qc=false,
          samples_per_shard=600,
          random_seed=9,
          sv_per_shard=qc_sv_per_shard,
          primary_contigs_fai=primary_contigs_fai,
          sv_per_shard=qc_sv_per_shard,
          sv_base_mini_docker=sv_base_mini_docker,
          sv_pipeline_docker=sv_pipeline_docker,
          sv_pipeline_qc_docker=sv_pipeline_docker
      }
    }
  }


  output {
    Array[File] refreshed_vcfs = select_first([SanitizeHeader.vcf_header_sanitized, AnnotateVcf.annotated_vcfs])
    Array[File] refreshed_vcf_indexes = select_first([SanitizeHeader.vcf_header_sanitized_index, AnnotateVcf.annotated_vcf_indexes])

    File? refreshed_vcf = ConcatFull.concat_vcf
    File? refreshed_vcf_idx = ConcatFull.concat_vcf_idx

    Array[File]? unrelated_vcfs = if defined(related_samples) then select_first([SanitizeUnrelated.vcf_header_sanitized, AnnotateUnrelated.annotated_vcfs]) else NONE_ARRAY
    Array[File]? unrelated_vcf_indexes = if defined(related_samples) then select_first([SanitizeUnrelated.vcf_header_sanitized_index, AnnotateUnrelated.annotated_vcf_indexes]) else NONE_ARRAY

    File? unrelated_vcf = ConcatFullUnrelated.concat_vcf
    File? unrelated_vcf_idx = ConcatFullUnrelated.concat_vcf_idx

    File sites_only_vcf = ConcatVcfs.concat_vcf
    File sites_only_vcf_index = ConcatVcfs.concat_vcf_idx

    File? sites_only_unrelated_vcf = ConcatUnrelated.concat_vcf
    File? sites_only_unrelated_vcf_index = ConcatUnrelated.concat_vcf_idx

    File? per_sample_sv_counts = GetVcfStats.sv_counts
    File? sites_info = GetVcfStats.sites_info

    File? sites_qc_tarball = SiteQc.sv_vcf_qc_output
    File? bed_file = SiteQc.vcf2bed_output
    File? duplicate_records = SiteQc.duplicate_records_output
    File? duplicate_counts_output = SiteQc.duplicate_counts_output

    File? unrelated_sites_qc_tarball = UnrelatedQc.sv_vcf_qc_output
    File? unrelated_bed_file = UnrelatedQc.vcf2bed_output

    Array[File]? vid_rename_maps = ApplyNCRAndRefArtifactFilters.id_rename_maps
  }
}
