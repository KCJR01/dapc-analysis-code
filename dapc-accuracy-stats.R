#install.packages(c("adegenet", "dartR", "ggplot2", "hierfstat"))

library(adegenet)
library(dartR)
library(ggplot2)
library(hierfstat)


if (!interactive()) pdf(NULL)

raw_data_folder = "C:/"
save_results_folder = "C:/"

# ---- Create Blank data frame for results ----
results <- data.frame("Pop Number", "Pop Replicate", "Number of Pops", "Individuals per Pop", "Sample Size",
                      "Sampling Replicate", "Fst", "Number SNP", 
                      "a priori accuracy (K)","a priori accuracy (assignment)",
                      "a priori accuracy (splitting)", "a priori accuracy (grouping)",
                      "de novo accuracy (K)", "de novo accuracy (splitting)", 
                      "de novo accuracy (grouping)")

# ---- Find files -----
files <- list.files(raw_data_folder)
# ==== Analysis loop ====
for (file in files){
  setwd(raw_data_folder)
  #---- Read data from file ----
  samplePop <- read.PLINK(file = file, ind.metafile = fileName, loc.metafile = fileName) 
  #---- Filter data ----
  ##for monomorphs
  samplePop <- gl.filter.monomorphs(samplePop)
  
  ##Recalc new metrics 
  samplePop <- gl.recalc.metrics(samplePop)
  
  ##For maf
  if (is.list(samplePop@other$loc.metrics) && !is.data.frame(samplePop@other$loc.metrics)) {
    samplePop@other$loc.metrics <- as.data.frame(samplePop@other$loc.metrics)
  }
  rownames(samplePop@other$loc.metrics) <- locNames(samplePop)
  samplePop <- gl.filter.maf(samplePop, threshold = 0.05)
  
  ##Final metric recalculatuon
  filteredPop <- gl.recalc.metrics(samplePop)
  
  
  #Assign Pop info to data frame 
  #---- Calculate new Fst an number of SNP ----
  popFst <- gl.fst.pop(filteredPop, percent = 95)[2]
  global_fst <- mean(c(popFst[2][1], popFst[3][1], popFst[7][1]), na.rm = TRUE)
  gl.report.fstat(filteredPop)
  popSNPNum <- length(filteredPop@loc.names)
  #---- a priori DAPC -----
  ##PC to retain
  pcRetain = nPop(samplePop) - 1 #k-1 (Thia 2023)

  ##Run DAPC
  dapc1 <- dapc(filteredPop, pop = filteredPop$pop, n.pca = pcRetain, n.da = 20)

  #---- De Novo DAPC ----
  ##K means clustering
  grp <- find.clusters.genlight(filteredPop, n.pca = 10, max.n.clust = 9, choose.n.clust = FALSE, criterion = "diffNgroup")
  ##Use pca equal to pops found in K cluster - 1 
  dapc2 <- dapc(filteredPop, pop = grp$grp, n.pca = length(levels(grp$grp))-1, n.da = 20)

############################### 
#### Determining Accuracy #####
############################### 
  accuracyStats <- list()
  
  # ==== A priori ====
  ##Uses 4 metrics: Determination of K, true assignment, pop splitting, pop grouping
  tbl <- table(pop(filteredPop), dapc1$assign)
  if (ncol(tbl) != nrow(tbl)){ #Incorrect K assignment. All other stats assigned "NA"
    accuracyStats[1] <- 0
    accuracyStats[2] <- "NA"
    accuracyStats[3] <- "NA"
    accuracyStats[4] <- "NA"
  } else{
    # ---- Correct K ----
    #accurate
    accuracyStats[1] <- 1
    # ---- True accuracy metric (Only for a priori) ----
    
    i = 0 #Index for individual from dapc
    c = 0 #Number of correctly assigned individuals 
    for (pop in samplePop@pop){
      i <- i + 1
      if ((as.integer(pop)) == ((dapc1[["assign"]][i]))){c <- c+1}
    }
    true_assign_accuracy <- c/i
    accuracyStats[2] <- true_assign_accuracy
    # ---- No splitting of true pops (percentage) ----
    ###Takes assignment accuracy from all rows, adds them, and then divides by number of rows
    total_accuracy <- 0
    for (i in seq(1: nrow(tbl))){
      total_inds <- sum (tbl[i, ])
      correctly_assigned <- max(tbl[i, ])
      total_accuracy <- total_accuracy + (correctly_assigned/total_inds)
    }
    non_splitting_accuracy <- total_accuracy/nrow(tbl)
    accuracyStats[3] <- non_splitting_accuracy
    
    # ---- All clusters have correct amount. Use mean absolute percent error ----
    #MAPE = Sum[|(actual -  predicted)|/predicted]/ncol
    sum_abs_error <- 0 
    for (i in seq(1: ncol(tbl))){
      total_inds <- sum (tbl[i, ]) #predicted
      cluster_size <- sum(tbl[, i]) #actual
      abs_error <- abs(cluster_size - total_inds) #|actual-predicted|
      percent_error <- abs_error/total_inds #|actual - predicted|/predicted
      sum_abs_error <- sum_abs_error + percent_error #sum
    }
    mean_percent_error <- sum_abs_error/ncol(tbl) #/n
    mean_accuracy <- 1 - mean_percent_error #Inverts the value to "accuracy" (hopefully makes trend match other accuracy measures, might not be needed)
    accuracyStats[4] <- mean_accuracy
  }
  
  
  # ==== De Novo ====
  ##3 metrics: K determination, pop splitting, pop grouping
  tbl <- table(pop(filteredPop), dapc2$assign)
  if (ncol(tbl) != nrow(tbl)){ #inaccurate
    accuracyStats[5] <- 0
    accuracyStats[6] <- "NA"
    accuracyStats[7] <- "NA"
  } else{ #accurate
    
    # ---- Correct K ----
    accuracyStats[5] <- 1
    
    #This only runs if K selection was correct
    # ---- no splitting of true pops (percentage) ----
    ###Takes assignment accuracy from all rows, adds them, and then divides by number of rows
    total_accuracy <- 0
    for (i in seq(1: nrow(tbl))){
      total_inds <- sum (tbl[i, ])
      correctly_assigned <- max(tbl[i, ])
      total_accuracy <- total_accuracy + (correctly_assigned/total_inds)
    }
    non_splitting_accuracy <- total_accuracy/nrow(tbl)
    accuracyStats[6] <- non_splitting_accuracy
    
    # ---- All clusters have correct amount. Use mean absolute percent error ----
    ##MAPE = Sum[|(actual -  predicted)|/actual]/ncol
    ###
    sum_abs_error <- 0 
    for (i in seq(1: ncol(tbl))){
      total_inds <- sum (tbl[i, ]) #predicted
      cluster_size <- sum(tbl[, i]) #actual
      abs_error <- abs(cluster_size - total_inds) #|actual-predicted|
      percent_error <- abs_error/cluster_size #|actual - predicted|/actual
      sum_abs_error <- sum_abs_error + percent_error #sum
    }
    mean_percent_error <- sum_abs_error/ncol(tbl) #/n
    mean_accuracy <- 1 - mean_percent_error #Inverts the value to "accuracy" (hopefully makes trend match other accuracy measures, might not be needed)
    accuracyStats[7] <- mean_accuracy
  }
  


##################################
#### Save Stats to Data Frame ####
##################################
# ==== Create Frame ====
  ##Save info as list of [1]popnumber, [2]pop rep, [3]samp rep, [4]popsize, [5]sampsize, [6] samp rep,
  #[6]Fst, [7]SNP number, [8-end] accuracy stats
  popInfo <- ((strsplit(file, "_"))[[1]])[-c(1,8)]
  popInfoList <- list(popInfo[1], popInfo[2], popInfo[3], popInfo[4], popInfo[5], popInfo[6], popFst, popSNPNum, 
                      accuracyStats[1], accuracyStats[2], accuracyStats[3], accuracyStats[4], 
                      accuracyStats[5], accuracyStats[6], accuracyStats[7])
  ##Change list to numeric
  i <- 0
  for (entry in popInfoList){
    i <- i+1
    if (is.na(entry) == FALSE){
      popInfoList[i] <- as.numeric(entry)
    }
  }
  
  results <- rbind(results, popInfoList)
} 

# ==== Save to file ====
setwd(save_results_folder)
split_file_name <- strsplit(raw_data_folder, split = "/")
snps = split_file_name[[1]][length(split_file_name[[1]])-1]
pop_name = split_file_name[[1]][length(split_file_name[[1]])]
results_name = paste(paste(snps, pop_name, sep = "_"), ".tsv", sep = "")
write.table(results, file = results_name, sep = "\t", row.names = FALSE, col.names = FALSE)
if (!interactive()) dev.off()


