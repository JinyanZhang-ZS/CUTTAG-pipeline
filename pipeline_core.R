suppressPackageStartupMessages({
  library(data.table)
  library(DiffBind)
  library(ggplot2)
})

run_pipeline <- function(args) {
  meta <- fread(args$samples, header = FALSE, sep = "\t")
  setnames(meta, c("bam","group","protein","peak_type","rep"))
  is_abs <- function(p) grepl("^/|^[A-Za-z]:[/\\\\]", p)
  meta[, bam := ifelse(is_abs(bam), bam, file.path(args$bams_dir, bam))]
  meta[, group_full := sprintf("%s_%s", group, protein)]
  meta[, mark := protein]
  meta[, rep := ifelse(grepl("^\\d+$", rep), paste0("rep", rep), rep)]
  norm_pt <- function(x) {
    x <- tolower(x)
    if (x %in% c("broad","br","b")) return("broad")
    if (x %in% c("narrow","na","n")) return("narrow")
    stop(sprintf("未知 peak_type: %s", x))
  }
  meta[, peak_type := vapply(peak_type, norm_pt, character(1))]
  meta[, peak_ext  := ifelse(peak_type=="broad","broadPeak","narrowPeak")]
  meta[, PeakCaller := ifelse(peak_type=="narrow","narrow","bed")]
  meta[, peak_file := file.path(args$peaks_dir,
    sprintf("%s_%s_peaks.%s", group_full, rep, peak_ext))]
  meta <- meta[file.exists(peak_file)]
  comps <- fread(args$comparisons, header = FALSE, sep = "\t")
  setnames(comps, c("Ctrl","Case"))
  marks <- unique(meta$mark)

  for (mk in marks) {
    sub <- meta[mark == mk]
    comps_mk <- comps[grepl(paste0("_", mk, "$"), Ctrl) & grepl(paste0("_", mk, "$"), Case)]
    if (nrow(sub) < 2 || nrow(comps_mk) == 0) next

    ss <- data.frame(
      SampleID   = paste(sub$group_full, sub$rep, sep = "_"),
      Tissue     = mk,
      Factor     = mk,
      Condition  = sub$group_full,
      Replicate  = as.integer(sub("^rep","",sub$rep)),
      bamReads   = sub$bam,
      Peaks      = sub$peak_file,
      PeakCaller = sub$PeakCaller,
      stringsAsFactors = FALSE
    )
    dbaObj <- dba(sampleSheet = ss)
    dbaObj <- dba.count(dbaObj,
      summits = if (args$summits < 0) FALSE else args$summits,
      minOverlap = args$minOverlap,
      bUseSummarizeOverlaps = args$bUseSummarizeOverlaps,
      bParallel = (args$threads > 1)
    )
    consensus <- dba.peakset(dbaObj, bRetrieve = TRUE, DataType = DBA_DATA_FRAME)
    fwrite(as.data.table(consensus)[, .(CHR, START, END)],
           file.path(args$outdir, "counts", sprintf("%s.consensus.bed", mk)),
           sep = "\t", col.names = FALSE)
    dbaObj_reads <- dba.count(dbaObj, peaks = NULL, score = DBA_SCORE_READS)
    counts_reads <- as.data.table(dba.peakset(dbaObj_reads, bRetrieve = TRUE, DataType = DBA_DATA_FRAME))
    fwrite(counts_reads,
           file.path(args$outdir, "counts", sprintf("%s.raw_counts.tsv", mk)), sep="\t")
    dbaObj_norm <- dba.count(dbaObj, peaks = NULL, score = DBA_SCORE_NORMALIZED)
    counts_norm <- as.data.table(dba.peakset(dbaObj_norm, bRetrieve = TRUE, DataType = DBA_DATA_FRAME))
    fwrite(counts_norm,
           file.path(args$outdir, "counts", sprintf("%s.normalized_counts.tsv", mk)), sep="\t")

    for (i in seq_len(nrow(comps_mk))) {
      gA <- comps_mk$Ctrl[i]; gB <- comps_mk$Case[i]
      if (!all(c(gA,gB) %in% names(dbaObj$masks))) next
      nA <- sum(dbaObj$masks[[gA]]); nB <- sum(dbaObj$masks[[gB]])
      if (nA >= 2 && nB >= 2) {
        dbaC <- dba.contrast(dbaObj, group1 = dbaObj$masks[[gA]],
                             group2 = dbaObj$masks[[gB]], name1=gA, name2=gB)
        dbaC <- dba.analyze(dbaC, method=DBA_DESEQ2, bParallel=(args$threads > 1))
        rep_all <- dba.report(dbaC, method=DBA_DESEQ2, th=1, bUsePval=FALSE,
                              bCounts=TRUE, bNormalized=FALSE)
        if (is.null(rep_all) || length(rep_all)==0) next
        all_dt <- as.data.table(as.data.frame(rep_all))
        setnames(all_dt,"p.value","PValue")
      } else {
        suppressPackageStartupMessages({library(edgeR)})
        read_cols <- setdiff(colnames(counts_reads), c("CHR","START","END"))
        idxA <- which(dbaObj$masks[[gA]]); idxB <- which(dbaObj$masks[[gB]])
        keep_idx <- c(idxA, idxB)
        counts <- as.matrix(counts_reads[, ..read_cols][,keep_idx,drop=FALSE])
        peak_id <- if ("PeakID" %in% names(counts_reads)) counts_reads$PeakID
                   else sprintf("%s:%s-%s", counts_reads$CHR, counts_reads$START, counts_reads$END)
        rownames(counts) <- peak_id
        group <- factor(c(rep("A", length(idxA)), rep("B", length(idxB))))
        y <- DGEList(counts=counts, group=group); y <- calcNormFactors(y)
        design <- model.matrix(~ group)
        fit <- glmFit(y, design, dispersion=args$disp); lrt <- glmLRT(fit, coef=2)
        stats <- as.data.table(lrt$table)
        stats[, FDR := p.adjust(PValue, method="BH")]
        all_dt <- cbind(
          counts_reads[, .(seqnames=CHR, start=START, end=END)],
          data.table(Fold=stats$logFC, PValue=stats$PValue, FDR=stats$FDR),
          counts, check.names=FALSE
        )
      }
      out_prefix <- file.path(args$outdir,"diff",sprintf("%s_%s_vs_%s",mk,gA,gB))
      fwrite(all_dt, paste0(out_prefix,".DiffBind_all.tsv"), sep="\t")
      sig1 <- all_dt[FDR < args$fdr_cutoff & abs(Fold) >= args$lfc_cutoff]
      if (nrow(sig1)>0)
        fwrite(sig1[,.(seqnames,start,end)], paste0(out_prefix,".sig1.bed"),
               sep="\t",col.names=FALSE)
      sig2 <- all_dt[PValue < args$fdr_cutoff & abs(Fold) >= args$lfc_cutoff]
      if (nrow(sig2)>0)
        fwrite(sig2[,.(seqnames,start,end)], paste0(out_prefix,".sig2.bed"),
               sep="\t",col.names=FALSE)
      dt <- copy(all_dt)
      dt[, log2FC := Fold]; dt[, negLog10FDR := -log10(pmax(FDR,1e-300))]
      dt[, direction := ifelse(FDR<args$fdr_cutoff & abs(log2FC)>=args$lfc_cutoff,
                               ifelse(log2FC>0,"Up","Down"),"NS")]
      volcano_colors <- c(Down="#377eb8",NS="grey70",Up="#e41a1c")
      p_vol <- ggplot(dt, aes(x=log2FC,y=negLog10FDR,color=direction))+
        geom_point(size=1.2,alpha=0.8)+
        scale_color_manual(values=volcano_colors)+theme_bw()
      ggsave(paste0(out_prefix,".volcano.png"),p_vol,width=6.5,height=5,dpi=300)
    }
    saveRDS(dbaObj, file.path(args$outdir,"meta",sprintf("dba_%s.rds",mk)))
  }
}

run_pipeline(args)