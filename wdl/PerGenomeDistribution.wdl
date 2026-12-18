version 1.0

import "Structs.wdl"
import "Utils.wdl" as util

# Profiles the distribution of SVs carried per genome: SV type, length and allele frequency.
#
# Input VCFs (e.g. one per contig) are optionally subset to a random sample subset and preprocessed with bcftools.
# Allele frequencies are annotated with bcftools +fill-tags on the (subset) samples. Each shard is processed in a
# single streaming pass (no intermediate VCFs) that writes a table of one row per non-ref genotype. Shard tables are
# gathered into one bgzipped table, which is read in chunks to plot per-genome distributions (mean per genome across
# all genomes, with the standard deviation across genomes as error bars).
#
# Notes:
#  - All VCFs are assumed to contain the same samples; the sample list is taken from the first VCF.
#  - Variants "carried" by a sample are those with a non-ref GT. Genotypes without GT (e.g. CN-only mCNVs) are ignored.
#  - Sample subsetting and preprocessing options are applied in a single "bcftools view" call. bcftools subsets
#    samples before evaluating filter expressions, so FORMAT-based expressions see only the retained samples. By default
#    --no-update is used so that AC/AN are not recomputed on subsetting; AF is the only tag computed (+fill-tags -t AF).

workflow PerGenomeDistribution {
  input {
    Array[File] vcfs                          # Per-contig VCFs (can be un-indexed; they are streamed)
    String prefix

    Int? n_subsample                          # If provided, randomly select this many samples
    Int subsample_seed = 0

    # Options appended to "bcftools view" and applied to each VCF before sample subsetting,
    # e.g. "-i 'FILTER==\"PASS\"' -f PASS"
    String? bcftools_preprocessing_options

    # Lower bounds (bp) of SVLEN bins; bins are [edge_i, edge_i+1) with a final bin [last edge, inf), plus a bin
    # below the first edge. Bins containing no variants are not plotted.
    Array[Int] length_bin_edges = [50, 200, 500, 1000, 5000, 10000, 20000, 50000]

    String sv_base_mini_docker
    String sv_pipeline_docker

    RuntimeAttr? runtime_attr_get_samples
    RuntimeAttr? runtime_attr_subsample
    RuntimeAttr? runtime_attr_process_shard
    RuntimeAttr? runtime_attr_gather_tables
    RuntimeAttr? runtime_attr_plot
  }

  call util.GetSampleIdsFromVcf {
    input:
      vcf = vcfs[0],
      sv_base_mini_docker = sv_base_mini_docker,
      runtime_attr_override = runtime_attr_get_samples
  }

  if (defined(n_subsample)) {
    call util.RandomSubsampleStringArray {
      input:
        strings = GetSampleIdsFromVcf.out_file,
        seed = subsample_seed,
        subset_size = select_first([n_subsample]),
        prefix = "~{prefix}.subsample",
        sv_pipeline_docker = sv_pipeline_docker,
        runtime_attr_override = runtime_attr_subsample
    }
  }

  Int n_samples = if defined(n_subsample) then select_first([n_subsample]) else length(GetSampleIdsFromVcf.out_array)

  scatter (i in range(length(vcfs))) {
    call ProcessShard {
      input:
        vcf = vcfs[i],
        samples_list = RandomSubsampleStringArray.subsampled_strings_file,
        bcftools_preprocessing_options = bcftools_preprocessing_options,
        prefix = "~{prefix}.shard_~{i}",
        sv_base_mini_docker = sv_base_mini_docker,
        runtime_attr_override = runtime_attr_process_shard
    }
  }

  call GatherTables {
    input:
      tables = ProcessShard.table,
      prefix = prefix,
      sv_base_mini_docker = sv_base_mini_docker,
      runtime_attr_override = runtime_attr_gather_tables
  }

  call PlotDistributions {
    input:
      table = GatherTables.table,
      samples_list = select_first([RandomSubsampleStringArray.subsampled_strings_file, GetSampleIdsFromVcf.out_file]),
      n_samples = n_samples,
      length_bin_edges = length_bin_edges,
      prefix = prefix,
      sv_pipeline_docker = sv_pipeline_docker,
      runtime_attr_override = runtime_attr_plot
  }

  output {
    File per_genome_table = GatherTables.table
    File? subsampled_samples_list = RandomSubsampleStringArray.subsampled_strings_file
    File svtype_plot = PlotDistributions.svtype_plot
    File svlen_plot = PlotDistributions.svlen_plot
    File af_plot = PlotDistributions.af_plot
    Array[File] svtype_by_length_plots = PlotDistributions.svtype_by_length_plots
    Array[File] af_by_svtype_plots = PlotDistributions.af_by_svtype_plots
    Array[File] af_by_svtype_and_length_plots = PlotDistributions.af_by_svtype_and_length_plots
  }
}

# Single streaming pass: [subset samples + preprocess in one bcftools view] -> annotate AF -> list carried variants.
# Writes a bgzipped table (no header) with one row per non-ref genotype.
task ProcessShard {
  input {
    File vcf
    File? samples_list
    String? bcftools_preprocessing_options
    Boolean no_update_on_subset = true         # If true, do not recompute AC/AN when subsetting (AF is computed by +fill-tags)
    String prefix
    String sv_base_mini_docker
    RuntimeAttr? runtime_attr_override
  }

  Boolean do_view = defined(bcftools_preprocessing_options) || defined(samples_list)
  String no_update_flag = if no_update_on_subset then "--no-update" else ""
  String subset_flag = if defined(samples_list) then "-S ~{samples_list} ~{no_update_flag}" else ""
  String view_stage = if do_view
    then "bcftools view --threads 2 -Ou ~{subset_flag} ~{bcftools_preprocessing_options} ~{vcf} |"
    else ""
  String fill_tags_src = if do_view then "-" else vcf

  Float input_size = size(vcf, "GiB")
  RuntimeAttr default_attr = object {
    cpu_cores: 2,
    mem_gb: 3.75,
    disk_gb: ceil(10 + input_size * 1.5),
    boot_disk_gb: 10,
    preemptible_tries: 3,
    max_retries: 1
  }
  RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])

  command <<<
    set -euo pipefail

    # Output columns: sample_id, variant_id, SVTYPE, SVLEN, AF. Only samples with a non-ref GT are listed.
    ~{view_stage} \
    bcftools +fill-tags ~{fill_tags_src} -Ou -- -t AF | \
    bcftools query \
      -i 'GT="alt"' \
      -f '[%SAMPLE\t%ID\t%INFO/SVTYPE\t%INFO/SVLEN\t%INFO/AF\n]' | \
    bgzip -c > ~{prefix}.table.tsv.gz
  >>>

  output {
    File table = "~{prefix}.table.tsv.gz"
  }

  runtime {
    cpu: select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])
    memory: select_first([runtime_attr.mem_gb, default_attr.mem_gb]) + " GiB"
    disks: "local-disk " + select_first([runtime_attr.disk_gb, default_attr.disk_gb]) + " HDD"
    bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb, default_attr.boot_disk_gb])
    docker: sv_base_mini_docker
    preemptible: select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
    maxRetries: select_first([runtime_attr.max_retries, default_attr.max_retries])
    noAddress: true
  }
}

# Concatenates bgzipped shard tables (valid since bgzip blocks concatenate) and prepends a header
task GatherTables {
  input {
    Array[File] tables
    String prefix
    String sv_base_mini_docker
    RuntimeAttr? runtime_attr_override
  }

  Float input_size = size(tables, "GiB")
  RuntimeAttr default_attr = object {
    cpu_cores: 1,
    mem_gb: 1,
    disk_gb: ceil(10 + input_size * 2),
    boot_disk_gb: 10,
    preemptible_tries: 3,
    max_retries: 1
  }
  RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])

  command <<<
    set -euo pipefail
    printf 'sample_id\tvariant_id\tSVTYPE\tSVLEN\tAF\n' | bgzip -c > ~{prefix}.per_genome_variants.tsv.gz
    cat ~{sep=" " tables} >> ~{prefix}.per_genome_variants.tsv.gz
  >>>

  output {
    File table = "~{prefix}.per_genome_variants.tsv.gz"
  }

  runtime {
    cpu: select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])
    memory: select_first([runtime_attr.mem_gb, default_attr.mem_gb]) + " GiB"
    disks: "local-disk " + select_first([runtime_attr.disk_gb, default_attr.disk_gb]) + " HDD"
    bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb, default_attr.boot_disk_gb])
    docker: sv_base_mini_docker
    preemptible: select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
    maxRetries: select_first([runtime_attr.max_retries, default_attr.max_retries])
    noAddress: true
  }
}

# Plots per-genome distributions from the gathered table. The table is read in chunks and reduced to per-genome counts
# per (SVTYPE, SVLEN bin, AF bin) cell; plots show the mean per genome (including genomes with zero such variants),
# with the standard deviation across genomes as error bars.
task PlotDistributions {
  input {
    File table
    File samples_list                         # Samples in the table (all samples, including those with no variants)
    Int n_samples
    Array[Int] length_bin_edges
    String prefix
    String sv_pipeline_docker
    RuntimeAttr? runtime_attr_override
  }

  Float input_size = size(table, "GiB")
  RuntimeAttr default_attr = object {
    cpu_cores: 1,
    mem_gb: 12,
    disk_gb: ceil(10 + input_size * 2),
    boot_disk_gb: 10,
    preemptible_tries: 3,
    max_retries: 1
  }
  RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])

  command <<<
    set -euo pipefail
    python3 <<CODE
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd

    prefix = "~{prefix}"
    n_samples = ~{n_samples}
    edges = np.array([int(x) for x in "~{sep="," length_bin_edges}".split(",")])
    # Length bin codes: 0..len(edges) as described above, len(edges)+1 = missing SVLEN (encoded as -1)
    MISSING_LEN = len(edges) + 1
    n_len = len(edges) + 2

    # AF bins: decade bins [1e-k, 1e-(k-1)) from the decade containing the minimum possible AF, 1/(2*n_samples) for diploid
    # genotypes, up to 1 (the last bin includes AF=1). Carried variants always have AF>0.
    k_min = int(np.floor(np.log10(1.0 / (2 * n_samples))))
    af_edges = np.array([float(f"1e{k}") for k in range(k_min, 1)])
    n_af = len(af_edges) - 1

    sample_index = pd.Index([line.strip() for line in open("~{samples_list}") if line.strip()])
    if len(sample_index) != n_samples:
      raise ValueError(f"samples_list has {len(sample_index)} samples, expected {n_samples}")
    svtype_ids = {}
    # SVTYPE has only a handful of distinct values, so a generous fixed radix leaves ample int64 headroom
    # (samples * 2^16 * n_len * n_af << 2^63) without needing to know the exact number in advance
    SVTYPE_RADIX = 2 ** 16

    # Every row is encoded as a single int64 key (sample, SVTYPE, length bin, AF bin) with vectorized operations;
    # keys are tallied per chunk with np.unique, and tallies are merged into a running Series. Memory is bounded by the
    # number of distinct per-genome cells (a few million for ~10k genomes), not by the number of table rows.
    def encode(df):
      sample_codes = sample_index.get_indexer(df["sample_id"].cat.categories)[df["sample_id"].cat.codes.values]
      if (sample_codes < 0).any():
        raise ValueError("Table contains samples not in samples_list")
      svt_map = np.array([svtype_ids.setdefault(c, len(svtype_ids)) for c in df["SVTYPE"].cat.categories], dtype=np.int64)
      svt = svt_map[df["SVTYPE"].cat.codes.values]

      svlen = df["SVLEN"].values
      lb = np.where(svlen == -1, MISSING_LEN, np.searchsorted(edges, np.abs(svlen), side="right"))

      af = df["AF"]
      if af.str.contains(",", regex=False).any():
        af = af.str.split(",").str[0]
      af = pd.to_numeric(af).values
      ab = np.clip(np.searchsorted(af_edges, af, side="right") - 1, 0, n_af - 1).astype(np.int64)

      return (((sample_codes.astype(np.int64) * SVTYPE_RADIX + svt) * n_len + lb) * n_af + ab)

    acc = None
    reader = pd.read_csv("~{table}", sep="\t", chunksize=2000000, usecols=["sample_id", "SVTYPE", "SVLEN", "AF"],
                         dtype={"sample_id": "category", "SVTYPE": "category", "SVLEN": "int64", "AF": "str"},
                         keep_default_na=False)
    for chunk in reader:
      keys, counts = np.unique(encode(chunk), return_counts=True)
      g = pd.Series(counts, index=keys)
      acc = g if acc is None else acc.add(g, fill_value=0)
    if acc is None:
      raise ValueError("No variants in table")
    acc = acc.astype(np.int64)

    # Decode keys into per-genome cell counts
    k = acc.index.values
    af_idx, k = k % n_af, k // n_af
    len_idx, k = k % n_len, k // n_len
    svt_idx, sample_idx = k % SVTYPE_RADIX, k // SVTYPE_RADIX
    svtype_names = {i: name for name, i in svtype_ids.items()}
    acc = pd.DataFrame({
      "sample_id": sample_idx,
      "SVTYPE": [svtype_names[i] for i in svt_idx],
      "length_bin": len_idx,
      "af_bin": af_idx,
      "n": acc.values,
    })

    def per_genome(cols):
      # mean and SD across all n_samples genomes (genomes with no variants count as zero) for the marginal over cols
      m = acc.groupby(["sample_id"] + cols)["n"].sum().reset_index()
      m["n2"] = m["n"].astype(float) ** 2
      r = m.groupby(cols).agg(s=("n", "sum"), s2=("n2", "sum"))
      mean = r["s"] / n_samples
      sd = np.sqrt(np.maximum(r["s2"] / n_samples - mean ** 2, 0))
      return pd.DataFrame({"mean": mean, "sd": sd})

    svtypes = sorted(acc["SVTYPE"].unique())
    # Only bins containing at least one variant are displayed
    # (variants with missing SVLEN are excluded from all length-based plots)
    len_bins = sorted(b for b in acc["length_bin"].unique() if b != MISSING_LEN)
    af_bins = sorted(acc["af_bin"].unique())
    colors = dict(zip(svtypes, plt.get_cmap("tab10").colors * 3))

    def fmt(x):
      return f"{x // 1000000}M" if x >= 1000000 and x % 1000000 == 0 else (f"{x // 1000}k" if x >= 1000 and x % 1000 == 0 else str(x))

    def fmt_af(x):
      return f"{x:g}"

    def length_label(b):
      if b == 0:
        return f"<{fmt(edges[0])}"
      if b == len(edges):
        return f">={fmt(edges[-1])}"
      return f"{fmt(edges[b - 1])}-{fmt(edges[b])}"

    def af_label(b):
      close = "]" if b == n_af - 1 else ")"
      return f"[{fmt_af(af_edges[b])}, {fmt_af(af_edges[b + 1])}{close}"

    ylabel = "Mean variants per genome"

    def get(stats, index, col):
      return stats[col].reindex(index, fill_value=0).values

    def simple_bar(path, labels, stats, index, title, xlabel, figsize):
      fig, ax = plt.subplots(figsize=figsize)
      ax.bar(range(len(labels)), get(stats, index, "mean"), yerr=get(stats, index, "sd"), capsize=2, color="#4c78a8")
      ax.set_xticks(range(len(labels)))
      ax.set_xticklabels(labels, rotation=60, ha="right")
      ax.set_ylabel(ylabel)
      ax.set_xlabel(xlabel)
      ax.set_title(title + "\nerror bars: SD across genomes")
      fig.tight_layout(); fig.savefig(path, dpi=150); plt.close(fig)

    def dense(cols):
      # Per-genome count vectors (length n_samples, zeros included) for every observed combination of cols
      out = {}
      for key, sub in acc.groupby(cols):
        v = np.zeros(n_samples)
        v[sub.groupby("sample_id")["n"].sum().index.values] = sub.groupby("sample_id")["n"].sum().values
        out[key] = v
      return out

    zeros = np.zeros(n_samples)

    def box(ax, arrays, labels, color, title=None, rotate=60):
      # Distribution across genomes of the number of variants carried; box = IQR, whiskers = 5th-95th percentile
      bp = ax.boxplot(arrays, whis=(5, 95), showfliers=False, patch_artist=True, widths=0.7,
                      medianprops=dict(color="black"))
      for patch in bp["boxes"]:
        patch.set_facecolor(color)
      ax.set_xticks(range(1, len(labels) + 1))
      ax.set_xticklabels(labels, rotation=rotate, ha="right" if rotate else "center")
      if title:
        ax.set_title(title)

    def panel_grid(nrows, ncols, cell_w, cell_h, **kw):
      return plt.subplots(nrows, ncols, figsize=(cell_w * ncols, cell_h * nrows), squeeze=False, **kw)

    title_n = f"(n={n_samples} genomes)"
    af_xlabel = "Allele frequency"

    # 1-3. Marginal distributions
    simple_bar(f"{prefix}.svtype.png", svtypes, per_genome(["SVTYPE"]), svtypes, f"SV type per genome {title_n}", "SVTYPE", (6, 4))
    simple_bar(f"{prefix}.svlen.png", [length_label(b) for b in len_bins], per_genome(["length_bin"]), len_bins, f"SV length per genome {title_n}", "SVLEN (bp)", (7, 4))
    simple_bar(f"{prefix}.af.png", [af_label(b) for b in af_bins], per_genome(["af_bin"]), af_bins, f"Allele frequency of variants per genome {title_n}", af_xlabel, (8, 4))

    ylabel_box = "Variants per genome"
    MAX_PANELS_PER_PAGE = 8

    def paged_boxes(name, suptitle, panels, ncols=4):
      # panels: list of (title, arrays, labels, color). Splits into pages of at most MAX_PANELS_PER_PAGE panels.
      chunks = [panels[k:k + MAX_PANELS_PER_PAGE] for k in range(0, len(panels), MAX_PANELS_PER_PAGE)]
      for page, chunk in enumerate(chunks, 1):
        nc = min(ncols, len(chunk))
        fig, axes = panel_grid(int(np.ceil(len(chunk) / nc)), nc, 4.2, 3.6)
        for ax, (title, arrays, labels, color) in zip(axes.flat, chunk):
          box(ax, arrays, labels, color, title)
          ax.set_ylabel(ylabel_box)
        for ax in list(axes.flat)[len(chunk):]:
          ax.axis("off")
        page_str = f" (page {page}/{len(chunks)})" if len(chunks) > 1 else ""
        fig.suptitle(f"{suptitle} {title_n}{page_str}")
        fig.tight_layout(rect=[0, 0, 1, 0.95]); fig.savefig(f"{name}.page{page:02d}.png", dpi=150); plt.close(fig)

    # SV types with no variants with known SVLEN (e.g. CTX with SVLEN always -1) are left out of length-based plots
    known_len = acc[acc["length_bin"] != MISSING_LEN]
    len_svtypes = sorted(known_len["SVTYPE"].unique())
    print("SV types excluded from length-based plots (no SVLEN):", sorted(set(svtypes) - set(len_svtypes)))

    # 4. SV length distribution per SV type: one panel per SV type, one box per (non-empty) length bin
    d = dense(["SVTYPE", "length_bin"])
    panels = []
    for t in len_svtypes:
      bins = sorted(known_len.loc[known_len["SVTYPE"] == t, "length_bin"].unique())
      panels.append((t, [d[(t, b)] for b in bins], [length_label(b) for b in bins], colors[t]))
    paged_boxes(f"{prefix}.svtype_by_length", "Variants per genome by SV type and length bin", panels)

    # 5. AF distribution per SV type: one panel per SV type, one box per (non-empty) AF bin
    d = dense(["SVTYPE", "af_bin"])
    panels = []
    for t in svtypes:
      bins = sorted(acc.loc[acc["SVTYPE"] == t, "af_bin"].unique())
      panels.append((t, [d[(t, b)] for b in bins], [af_label(b) for b in bins], colors[t]))
    paged_boxes(f"{prefix}.af_by_svtype", "Variants per genome by SV type and allele frequency", panels)

    # 6. AF distribution per SV type and length bin: separate pages for each SV type, one panel per length bin
    d = dense(["SVTYPE", "length_bin", "af_bin"])
    for t in len_svtypes:
      sub = known_len[known_len["SVTYPE"] == t]
      panels = []
      for b in sorted(sub["length_bin"].unique()):
        bins = sorted(sub.loc[sub["length_bin"] == b, "af_bin"].unique())
        panels.append((f"{t}: {length_label(b)}", [d[(t, b, a)] for a in bins], [af_label(a) for a in bins], colors[t]))
      paged_boxes(f"{prefix}.af_by_svtype_and_length.{t}", f"Variants per genome, {t}, by length bin and allele frequency", panels)
    CODE
  >>>

  output {
    File svtype_plot = "~{prefix}.svtype.png"
    File svlen_plot = "~{prefix}.svlen.png"
    File af_plot = "~{prefix}.af.png"
    Array[File] svtype_by_length_plots = glob("~{prefix}.svtype_by_length.page*.png")
    Array[File] af_by_svtype_plots = glob("~{prefix}.af_by_svtype.page*.png")
    Array[File] af_by_svtype_and_length_plots = glob("~{prefix}.af_by_svtype_and_length.*.png")
  }

  runtime {
    cpu: select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])
    memory: select_first([runtime_attr.mem_gb, default_attr.mem_gb]) + " GiB"
    disks: "local-disk " + select_first([runtime_attr.disk_gb, default_attr.disk_gb]) + " HDD"
    bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb, default_attr.boot_disk_gb])
    docker: sv_pipeline_docker
    preemptible: select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
    maxRetries: select_first([runtime_attr.max_retries, default_attr.max_retries])
    noAddress: true
  }
}
