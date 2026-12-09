source_file <- file.path("data", "Source_data.xlsx")
if (!file.exists(source_file)) stop("Set the working directory to the folder containing this script and data/Source_data.xlsx")
blocks <- data.frame(
 key = c("Figure1_1","Figure1_54","Figure1_3339","Figure1_3428","Figure1_4087","Figure1_4243","Figure1_4256","Figure1_4359","Figure1_4388","Figure1_4430","Figure1_5635","Figure1_5650","Figure1_5665","Figure1_5680","Figure1_5689","Figure1_5698","Figure2_1","Figure2_46","Figure2_63","Figure2_72","Figure2_81","Figure2_90","Figure2_99","Figure2_108","Figure2_130","Figure2_144","Figure3_1","Figure3_46","Figure3_69","Figure3_80","Figure3_91","Figure3_102","Figure3_113","Figure3_124","Figure3_135","Figure4_1","Figure4_12","Figure4_23","Figure4_34","Figure4_45","Figure4_56","Figure4_67","Figure4_78","Figure4_89","Figure4_99","Figure4_109","Figure4_119","Figure4_129","Figure4_139","Figure5_1","Figure5_8","Figure5_16","Figure5_24","Figure5_32","Figure5_40","Figure5_53","Figure5_66","Figure5_76","Figure5_86","Figure5_96","Figure5_106","Figure5_116","FigureS1_1","FigureS1_54","FigureS1_3339","FigureS2_1","FigureS2_1206","FigureS3_1","FigureS3_46","FigureS3_55","FigureS3_64","FigureS3_73","FigureS3_95","FigureS4_1","FigureS4_44","FigureS4_61","FigureS4_70","FigureS4_79","FigureS4_88","FigureS4_97","FigureS5_1","FigureS5_24","FigureS5_35","FigureS6_1","FigureS6_36","FigureS7_1","FigureS7_10","FigureS7_19","FigureS7_28","FigureS7_37","FigureS8_1","FigureS8_11"),
 sheet = c("Figure1","Figure1","Figure1","Figure1","Figure1","Figure1","Figure1","Figure1","Figure1","Figure1","Figure1","Figure1","Figure1","Figure1","Figure1","Figure1","Figure2","Figure2","Figure2","Figure2","Figure2","Figure2","Figure2","Figure2","Figure2","Figure2","Figure3","Figure3","Figure3","Figure3","Figure3","Figure3","Figure3","Figure3","Figure3","Figure4","Figure4","Figure4","Figure4","Figure4","Figure4","Figure4","Figure4","Figure4","Figure4","Figure4","Figure4","Figure4","Figure4","Figure5","Figure5","Figure5","Figure5","Figure5","Figure5","Figure5","Figure5","Figure5","Figure5","Figure5","Figure5","Figure5","FigureS1","FigureS1","FigureS1","FigureS2","FigureS2","FigureS3","FigureS3","FigureS3","FigureS3","FigureS3","FigureS3","FigureS4","FigureS4","FigureS4","FigureS4","FigureS4","FigureS4","FigureS4","FigureS5","FigureS5","FigureS5","FigureS6","FigureS6","FigureS7","FigureS7","FigureS7","FigureS7","FigureS7","FigureS8","FigureS8"),
 header = c(2,56,3340,3430,4089,4244,4258,4361,4390,4432,5637,5652,5667,5682,5691,5700,3,48,65,74,83,92,101,109,131,145,3,48,71,82,93,104,115,126,137,3,14,25,36,47,58,69,80,90,100,110,120,130,140,3,10,18,26,34,42,55,68,78,88,98,108,118,2,56,3341,3,1208,3,48,57,66,74,97,3,46,63,72,81,90,99,3,26,37,3,38,3,12,21,29,38,3,13),
 end = c(51,3336,3425,4084,4240,4253,4356,4385,4427,5632,5647,5662,5677,5686,5695,5704,43,60,69,78,87,96,105,127,141,271,43,66,77,88,99,110,121,132,167,9,20,31,42,53,64,75,86,96,106,116,126,136,155,5,13,21,29,37,50,63,73,83,93,103,113,123,51,3336,3483,1203,1254,43,52,61,70,92,108,41,58,67,76,85,94,103,21,32,43,33,84,7,16,25,34,19735,8,15),
 columns = c(2,50,5,18,50,2,4,5,3,4,7,4,7,4,4,4,18,9,11,11,11,11,11,4,10,5,20,8,21,21,21,21,20,19,5,8,19,6,6,8,6,6,6,6,5,6,6,6,35,4,4,4,4,4,4,4,4,4,4,4,4,4,2,50,50,4,6,12,13,13,13,5,5,18,9,11,11,11,11,11,7,6,6,5,4,6,6,11,13,8,4,4))
sd_block <- function(key) {
 z <- blocks[blocks$key == key, ]
 if (nrow(z) != 1L) stop("Unknown data block: ", key)
 as.data.frame(readxl::read_excel(source_file, sheet = z$sheet,
   range = readxl::cell_limits(c(z$header,1), c(z$end,z$columns)),
   .name_repair = "minimal", na = ""), check.names = FALSE)
}
output_folder <- function(name) {
 x <- file.path("outputs",name)
 dir.create(x,showWarnings=FALSE,recursive=TRUE)
 x
}
group_columns <- function(d, metadata = 1L) {
 vals <- lapply(seq_len(nrow(d)), function(i) as.numeric(unlist(d[i,-seq_len(metadata),drop=FALSE])))
 m <- max(lengths(vals))
 ans <- as.data.frame(lapply(vals,function(x)c(x,rep(NA_real_,m-length(x)))),check.names=FALSE)
 names(ans) <- as.character(d[[1]])
 ans
}
input_workbook <- function(name, tables, units = list()) {
 path <- file.path(tempdir(),paste0(name,".xlsx"))
 wb <- openxlsx::createWorkbook()
 for (sheet in names(tables)) {
  openxlsx::addWorksheet(wb,sheet)
  first <- if (sheet %in% names(units)) 2L else 1L
  if (first == 2L) openxlsx::writeData(wb,sheet,units[[sheet]],colNames=FALSE)
  openxlsx::writeData(wb,sheet,tables[[sheet]],startRow=first)
 }
 openxlsx::saveWorkbook(wb,path,overwrite=TRUE)
 path
}
remove_follicle_units <- function(d) {
 names(d) <- gsub(" (%)","",names(d),fixed=TRUE)
 if ("Mice" %in% names(d)) names(d)[names(d)=="Mice"] <- "Sample"
 d
}
prepare_culture <- function() {
 labels <- c("B. thetaiotaomicron"="BT","F. prausnitzii"="FP","M. gnavus"="RG","P. dorei"="PD", "B. animalis"="BL","P. intermedia"="PI","E. faecalis"="EF","E. coli"="EC","P. merdae"="PM","P. vulgatus"="PV")
 growth <- sd_block("FigureS2_1")
 growth$Group <- paste0(labels[as.character(growth$Group)],growth$Sample)
 na <- sd_block("Figure1_5635")
 na <- tidyr::pivot_longer(na,-1,names_to="Replicate",values_to="Value")
 na <- data.frame(Sample=paste0(labels[as.character(na[[1]])],sub("Sample","",na$Replicate)),Group="AddNA",Value=na$Value)
 names(na)[3] <- "烟酸消耗0h-24h"
 naprt <- sd_block("Figure1_5650");naprt[[1]]<-labels[as.character(naprt[[1]])]
 naprt <- group_columns(naprt);naprt$Group <- "NA";naprt<-naprt[,c("Group",setdiff(names(naprt),"Group"))]
 nad<-sd_block("Figure1_5665")
 nad<-tidyr::pivot_longer(nad,-1,names_to="Replicate",values_to="Value")
 nad<-data.frame(Group=paste0(labels[as.character(nad[[1]])],sub("Sample","",nad$Replicate)),`NAD+`=nad$Value,check.names=FALSE)
 tabs<-list(Growth=growth,NA_consumption=na,NAPRT=naprt,NAD=nad,KO=sd_block("FigureS2_1206"))
 keys<-c(Control="Figure1_5680",AddNA="Figure1_5689",AddNAM="Figure1_5698")
 for(cond in names(keys)) {
  d<-sd_block(keys[[cond]]);d[[1]]<-labels[as.character(d[[1]])]
  tabs[[cond]]<-group_columns(d)
 }
 input_workbook("Culture",tabs)
}
prepare_mouse <- function(pd=FALSE) {
 if (pd) {
  tabs<-list(发情=sd_block("FigureS4_1"),卵泡计数=remove_follicle_units(sd_block("FigureS4_44")),unused=data.frame(x=1))
  keys<-c(FSH="FigureS4_61",AMH="FigureS4_70",LH="FigureS4_79",E2="FigureS4_88",Prog="FigureS4_97")
 } else {
  tabs<-list(Weight=sd_block("FigureS3_1"),发情=sd_block("Figure2_1"),卵泡计数=remove_follicle_units(sd_block("Figure2_46")))
  keys<-c(FSH="Figure2_63",AMH="Figure2_72",LH="Figure2_81",E2="Figure2_90",Prog="Figure2_99",卵巢系数="FigureS3_46",卵巢周围脂肪="FigureS3_55",脾脏系数="FigureS3_64")
 }
 for(key in names(keys)) tabs[[key]]<-group_columns(sd_block(keys[[key]]),3L)
 if (!pd) {
  z<-sd_block("FigureS3_95")
  tabs$血液NAD<-tidyr::pivot_wider(z[,c(1,2,5)],names_from="Group",values_from=names(z)[5])
  tabs$血液NAD<-as.data.frame(tabs$血液NAD[,-1])
 }
 units<-setNames(as.list(rep("",length(keys))),names(keys))
 if (!pd) units$血液NAD<-"nmol/mL"
 input_workbook(if(pd)"Pd" else "Bt",tabs,units)
}
prepare_intervention <- function() {
 tabs<-list(发情=sd_block("Figure3_1"),卵泡计数=remove_follicle_units(sd_block("Figure3_46")))
 names(tabs$发情)[names(tabs$发情)=="Mice"]<-"MouseID"
 for(k in list(c("FSH","Figure3_69"),c("AMH","Figure3_80"),c("LH","Figure3_91"),c("E2","Figure3_102"),c("Prog","Figure3_113"),c("Niacin","Figure3_124"),c("Btqpcr","FigureS5_24"),c("B420qpcr","FigureS5_35"))) tabs[[k[1]]]<-group_columns(sd_block(k[2]))
 conv<-rbind(sd_block("Figure3_135"),sd_block("FigureS6_1"))
 code<-c("Bacteroides thetaiotaomicron"="BT","Faecalibacterium prausnitzii"="FP","Mediterraneibacter gnavus"="MG", "Ruminococcus gnavus"="MG","Phocaeicola dorei"="PD","Bifidobacterium animalis"="BL","Bifidobacterium animalis subsp. lactis B420"="BL", "Prevotella intermedia"="PI","Enterococcus faecalis"="EF","Escherichia coli"="EC","Parabacteroides merdae"="PM","Phocaeicola vulgatus"="PV")
 sample<-paste0(code[as.character(conv[[3]])],gsub("Sample","",conv[[1]]))
 if (anyNA(sample)|any(grepl("^NA",sample))) stop("Unrecognized culture strain")
 tabs$NAM<-data.frame(Sample=sample,Group=conv[[2]],Value=conv[[4]])
 tabs[["NA"]]<-data.frame(Sample=sample,Group=conv[[2]],Value=conv[[5]])
 names(tabs$NAM)[3]<-"NAM消耗0h-24h";names(tabs[["NA"]])[3]<-"NA生成24h-0h"
 ko<-sd_block("FigureS6_36");names(ko)<-c("Genome","pncA","niaP","pncB");tabs$KO<-ko
 unitkeys<-c("FSH","AMH","LH","E2","Prog","Niacin","Btqpcr","B420qpcr")
 input_workbook("Intervention",tabs,setNames(as.list(rep("",8)),unitkeys))
}
prepare_ovarian <- function() {
 keys<-c("Colonic Niacin"="Figure4_1","Blood Niacin"="Figure4_12","Ovarian Niacin"="Figure4_23", "Colonic NAM"="Figure4_34","Blood NAM"="Figure4_45","Ovarian NAM"="Figure4_56", "Ovarian NAD+"="Figure4_67","Ovarian NADH"="Figure4_78","Ratio of NAD+-NADH"="Figure4_89", "Ovarian NAPRT"="Figure4_99","Ovarian NAMPT"="Figure4_109","Ovarian CD38"="Figure4_119","Ovarian Parp1"="Figure4_129", "结肠GPR109A匀浆"="FigureS7_1","卵巢GPR109A匀浆"="FigureS7_10","卵巢SIRT1"="FigureS7_19")
 tabs<-lapply(keys,function(k)group_columns(sd_block(k)))
 units<-setNames(as.list(c("NA (ng/L)","NA (μg/L)","NA (μg/L)","NAM (ng/L)","NAM (ng/L)","NAM (ng/L)", "nmol/g tissue","nmol/g tissue","NAD+/NADH ratio",rep("Relative expression",4),"ng/L","ng/L","U/L")),names(keys))
 input_workbook("Ovarian",tabs,units)
}
