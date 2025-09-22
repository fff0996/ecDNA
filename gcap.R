library(gcap)
gcap-bam.R bam --tumourseq /BiO/Hyein/M1M2BAM/YON01-TD-070601.sorted.bam --normalseq /BiO/Hyein/M1M2BAM/YON01-BD-070601.sorted.bam --tumourname YON01-TD-070601 --normalname YON01-BD-070601 --jobname YON01 --outdir /BiO/Hyein/GCAP/result --allelecount_exe ~/miniconda3/envs/cancerit/bin/alleleCounter --g1000allelesprefix /BiO/Hyein/Reference/GCAP/1000G_loci_hg38/1kg.phase3.v5a_GRCh38nounref_allele_index_chr --g1000lociprefix /BiO/Hyein/Reference/GCAP/1000G_loci_hg38/1kg.phase3.v5a_GRCh38nounref_loci_chrstring_chr --GCcontentfile /BiO/Hyein/Reference/GCAP/GC_correction_hg38.txt --replictimingfile /BiO/Hyein/Reference/GCAP/RT_correction_hg38.txt --genome_build hg38 --model XGB11 
rection_hg38.txt --genome_build hg38 --model XGB11 

for ( i in TD[96:206]){
setwd("/BiO/Hyein/GCAP")
x <- i
x2 <- gsub("TD.*","BD",x)
hit <- grep(x2,BD,value=TRUE)
td <- x
bd <- hit
tfile <- paste("/BiO/Hyein/M1M2BAM/markdup/RemoveDup/",td,".dedup.bam",sep="")
nfile <- paste("/BiO/Hyein/M1M2BAM/markdup/RemoveDup/",bd,".dedup.bam",sep="")
tumorname <- td
normalname <- bd

makedir <- paste("mkdir ",tumorname,sep="")

system(makedir)
path <- paste("./",tumorname,sep="")
setwd(path)

ascat.prepareHTS(
tumourseqfile = tfile,
  normalseqfile = nfile,
  tumourname = tumorname,
  normalname = normalname,
allelecounter_exe = "~/miniconda3/envs/cancerit/bin/alleleCounter",
skip_allele_counting_normal = FALSE,
  skip_allele_counting_tumour = FALSE,
 alleles.prefix ="/BiO/Hyein/Reference/GCAP/1000G_loci_hg38/1kg.phase3.v5a_GRCh38nounref_allele_index_chr",
 loci.prefix = "/BiO/Hyein/Reference/GCAP/1000G_loci_hg38/1kg.phase3.v5a_GRCh38nounref_loci_chr",
gender = "XX",
genomeVersion = "hg38",
  nthreads = 12,
  tumourLogR_file = paste(tumorname,"_Tumor_LogR.txt",sep=""),
  tumourBAF_file = paste(tumorname,"_Tumor_BAF.txt",sep=""),
normalLogR_file = paste(tumorname,"_Normal_LogR.txt",sep=""),
normalBAF_file =paste(tumorname,"_Normal_BAF.txt",sep=""),
  loci_binsize = 500,
  min_base_qual= 10,
  additional_allelecounter_flags="-f 0")

cmd <- paste("sed -i \'s/_/:/g\' ./",tumorname,"_Tumor_LogR.txt",sep="")
system(cmd)
cmd <- paste("sed -i \'s/_/:/g\' ./" ,tumorname,"_Tumor_BAF.txt",sep="")
system(cmd)
cmd <- paste("sed -i \'s/_/:/g\' ./",tumorname,"_Normal_LogR.txt",sep="")
system(cmd)
cmd <- paste("sed -i \'s/_/:/g\' ./",tumorname,"_Normal_BAF.txt",sep="")
system(cmd)

ascat.bc <- ascat.loadData(
 paste(tumorname,"_Tumor_LogR.txt",sep=""),
  paste(tumorname,"_Tumor_BAF.txt",sep=""),
  paste(tumorname,"_Normal_LogR.txt",sep=""),
  paste(tumorname,"_Normal_BAF.txt",sep=""),
  #chrs = cn,
  gender = "XX",         # XY면 "XY"
  genomeVersion = "hg38"
)


ascat.bc = ascat.correctLogR(ascat.bc, GCcontentfile = "/BiO/Hyein/Reference/GCAP/GC_hg38.txt", replictimingfile = "/BiO/Hyein/Reference/GCAP/RT_hg38.txt")

ascat.bc <- ascat.aspcf(ascat.bc, penalty = 70)
ascat.output <- ascat.runAscat(ascat.bc, gamma = 1L, pdfPlot = TRUE)

# (ASCAT ≥ 3.1.0이면) QC도 추가
if (packageVersion("ASCAT") > "3.1.0") {
  QC <- ASCAT::ascat.metrics(ascat.bc, ascat.output)
  ascat.output <- c(ascat.output, list(QC = QC))
}
saveRDS(ascat.output, paste(tumorname,".ASCAT.rds",sep=""))


gcap.workflow(
  tumourseqfile = tfile,
  normalseqfile = nfile,
  tumourname = tummorrname,
  normalname = normalname,
  jobname = tumorname,
  outdir = "./",
  allelecounter_exe = "~/miniconda3/envs/cancerit/bin/alleleCounter",
  g1000allelesprefix = "/BiO/Hyein/Reference/GCAP/1000G_loci_hg38/1kg.phase3.v5a_GRCh38nounref_allele_index_chr",
  g1000lociprefix   = "/BiO/Hyein/Reference/GCAP/1000G_loci_hg38/1kg.phase3.v5a_GRCh38nounref_loci_chr",
  GCcontentfile     = "/BiO/Hyein/Reference/GCAP/GC_hg38.txt",
  replictimingfile  = "/BiO/Hyein/Reference/GCAP/RT_hg38.txt",
  skip_finished_ASCAT =TRUE,   # ★ 반드시 FALSE로!
  skip_ascat_call     = TRUE,
  result_file_prefix  = tumorname,
  include_type        = FALSE,
  genome_build        = "hg38",
  model               = "XGB11"
)

}

S01-062TD
