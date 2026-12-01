library(ggeffects)
library(glmmTMB)
library(stringr)


#================================================Read and Load Data==========================================================
hdp <- read.csv("C:\\", sep = "\t")

hdp <- hdp %>%
  rename(
    Pop = Pop.Number,
    Rep = Pop.Replicate,
    nPops = Number.of.Pops,
    Inds = Individuals.per.Pop,
    SampRep = Sampling.Replicate,
    SNP = Number.SNP,
    APA = a.priori.accuracy..K.,
    APT = a.priori.accuracy..assignment.,
    APS = a.priori.accuracy..splitting.,
    APG = a.priori.accuracy..grouping.,
    DNA = de.novo.accuracy..K.,
    DNS = de.novo.accuracy..splitting.,
    DNG = de.novo.accuracy..grouping.,
    Fst_post = Fst,
    Fst_pre = Pre.Filtering.Fst,
  )

hdp$Samp_f = as.factor(hdp$Sample.Size)


#Scaling SNP number to match other data (Fst, )
hdp$SNP = hdp$SNP/10000

#Bin Fst values into <0.01, 0.01<x<0.05, >0.05
hdp$Fst_f <- ifelse(
  is.na(hdp$Fst_post), NA, 
  ifelse(hdp$Fst_post <0.01, "< 0.01",
         ifelse(hdp$Fst_post>0.05, "> 0.05",
                ifelse(0.01<=hdp$Fst_post,ifelse(hdp$Fst_post<=0.05, "0.01 - 0.05", NA), NA)
         )
  )
)
hdp$Fst_f<- as.factor(hdp$Fst_f)


#Set Binary Values for a priori splitting metric
hdp$DNS_binary <- ifelse(
  is.na(hdp$DNS),NA,
  ifelse(hdp$DNS == 1, 1, 0)
)

#Set linear values for a priori splitting metric
hdp$DNS_linear <- ifelse(
  is.na(hdp$DNS), NA,
  ifelse(hdp$DNS == 1, NA, hdp$DNS)
)



#===============================MEMS============================================
#Metric 1: K determination
m1 <- glmmTMB(
  DNA ~ SNP + Samp_f + Fst_f + SNP*Fst_f + (1 | Pop),
  family = binomial(link = "logit"),
  data = hdp
)

#Metric 2.1 or 3.1: Binary accuracy 
m2 <- glmmTMB(
  DNS_binary ~ SNP + Samp_f + Fst_f + SNP *Fst_f + (1 | Pop), 
  family = binomial(link = "logit"),
  data = hdp
)

#Metric 2.2 or 3.2: Linear accuracy
m3 <- glmmTMB(
  DNS_linear ~ SNP + Samp_f + Fst_f  + SNP*Fst_f + (1 | Pop),
  family = beta_family(link = "logit"),
  data = hdp
)


#==================================Predictions===================================
#Metric 1
p_Fst <- ggpredict(m1, terms = c("SNP [all]", "Fst_f"))
p_Samp <- ggpredict(m1, terms = c("SNP [all]", "Samp_f"))

#Metric 2.1 or 3.1
p_Fst <- ggpredict(m2, terms = c("SNP [all]", "Fst_f"))
p_Samp <- ggpredict(m2, terms = c("SNP [all]", "Samp_f"))

#Metric 2.2 or 3.2
p_Fst <- ggpredict(m3, terms = c("SNP [all]", "Fst_f"))
p_Samp <- ggpredict(m3, terms = c("SNP [all]", "Samp_f"))
