files <- c("Figure1_S1_S2.R", "Figure2_S3_S4.R", "Figure3_S5_S6.R", "Figure4_S7.R", "Figure5_S8.R")
if (!file.exists("Source_data_reader.R")) stop("Set the working directory to the extracted code folder")
for (file in files) {
 message("Running ", file)
 source(file, local = new.env(parent = globalenv()), encoding = "UTF-8")
}
