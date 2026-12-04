version 1.0

import "ShardedAnnotateVcf.wdl" as anno
import "SanitizeHeader.wdl" as sanitize
import "TasksMakeCohortVcf.wdl" as tasks
import "CollectQcVcfWide.wdl" as collect
import "Utils.wdl" as util

workflow DropSamplesAndRefresh {
  input {
    File vcf
    String prefix

    String? bcftools_preprocessing_options
    String? drop_fields

    # AnnotateVcf
    Int anno_sv_per_shard
    File ped_file
    File par_bed
    File sample_pop_assignments


    String sv_pipeline_docker
    String sv_base_mini_docker
    String gatk_docker

    Array[File]? NONE_ARRAY
    File? NONE_FILE
    String? NONE_STRING
  }

  if (defined(bcftools_preprocessing_options)) {
    call collect.PreprocessVcf {
      input:
        vcf = vcf,
        prefix = "~{prefix}.preprocess",
        bcftools_preprocessing_options=bcftools_preprocessing_options,
        sv_base_mini_docker = sv_base_mini_docker
    }
  }

  if (defined(drop_fields)) {
    call sanitize.SanitizeHeaderTask {
      input:
        vcf=vcf,
        vcf_index="~{vcf}.tbi",
        prefix="{prefix}.sanitize",
        drop_fields=select_first([drop_fields]),
        sv_pipeline_docker=sv_pipeline_docker
    }
  }

  File vcf_ = select_first([SanitizeHeaderTask.out, PreprocessVcf.outvcf, vcf])
  File vcf_idx_ = vcf_ + ".tbi"

  call anno.ShardedAnnotateVcf {
    input:
      vcf=vcf_,
      vcf_idx = vcf_idx_,
      prefix=prefix,
      ped_file=ped_file,
      par_bed=par_bed,
      sample_pop_assignments=sample_pop_assignments,
      sv_per_shard=anno_sv_per_shard,
      gatk_docker=gatk_docker,
      sv_base_mini_docker=sv_base_mini_docker,
      sv_pipeline_docker=sv_pipeline_docker
  }


  call tasks.ConcatVcfs {
    input:
      vcfs=[ShardedAnnotateVcf.annotated_vcf],
      outfile_prefix="~{prefix}.sites_only",
      sites_only=true,
      sv_base_mini_docker=sv_base_mini_docker
  }


  output {
    File refreshed_vcf = ShardedAnnotateVcf.annotated_vcf
    File refreshed_vcf_indexes = ShardedAnnotateVcf.annotated_vcf_idx

    File sites_only_vcf = ConcatVcfs.concat_vcf
    File sites_only_vcf_index = ConcatVcfs.concat_vcf_idx
  }
}
