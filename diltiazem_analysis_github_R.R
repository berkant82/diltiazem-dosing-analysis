# ===================================================
# D??LT??AZEM ??ALI??MASI - ANAL??Z KODU
# ===================================================

# K??t??phaneler
library(tableone)
library(epitools)
library(flextable)

# ===== VER?? Y??KLEME =====
dosya_yolu <- file.choose()
df <- read.csv(dosya_yolu, sep=";", encoding="latin1")

# ===== TEMEL TANIMLAMALAR =====
names(df)[4] <- "treatment_group"
df$treatment_group <- factor(df$treatment_group,
                             levels = c(3, 2, 1),
                             labels = c("Low_Dose", "Standard_Bolus", "Standard_Infusion"))
# 24 numaral?? hasta d??zeltmesi
df[df$Patient_NB == 24, 
   "First_Dose_Ventricular_Rate_Response"] <- 2

df$Admission_MAP <- as.numeric(gsub(",", ".", df$Admission_MAP))
df$Control_MAP <- as.numeric(gsub(",", ".", df$Control_MAP))
df$BMI <- as.numeric(gsub(",", ".", df$BMI))

df$Complication_binary <- factor(df$Complication,
                                 levels = c(1, 2), labels = c("Yes", "No"))

df$Admission <- factor(df$Result,
                       levels = c(1, 2), labels = c("Discharge", "Hospital_admission"))

df$Gender <- factor(df$Gender)
df$CAD <- factor(df$CAD)
df$New_Onset_AF <- factor(df$New_Onset_AF)
df$Use_of_Antiarrhytmic <- factor(df$Use_of_Antiarrhytmic)

# ===== TABLO 1 =====
degiskenler <- c("Age","Gender","CAD","New_Onset_AF",
                 "Use_of_Antiarrhytmic","Pulse_Admission",
                 "Admission_SP","Admission_DP","Admission_MAP","BMI")
kategorik <- c("Gender","CAD","New_Onset_AF","Use_of_Antiarrhytmic")

tablo1 <- CreateTableOne(
  vars = degiskenler,
  strata = "treatment_group",
  data = df,
  factorVars = kategorik)
print(tablo1, showAllLevels = FALSE, smd = TRUE)

# ===== PR??MER SONU?? =====
vrr_tablo <- table(df$First_Dose_Ventricular_Rate_Response,
                   df$treatment_group)
vrr_tablo
chisq.test(vrr_tablo)

pairwise.prop.test(
  x = c(61, 53, 45),
  n = c(105, 59, 50),
  p.adjust.method = "bonferroni")

# OR - LD vs SB
vrr_LD_SB <- matrix(c(61, 44, 53, 6), nrow=2,
                    dimnames = list(c("Yes","No"), c("Low_Dose","Standard_Bolus")))
oddsratio(vrr_LD_SB)$measure

# OR - LD vs SI
vrr_LD_SI <- matrix(c(61, 44, 45, 5), nrow=2,
                    dimnames = list(c("Yes","No"), c("Low_Dose","Standard_Infusion")))
oddsratio(vrr_LD_SI)$measure

# OR - SB vs SI
vrr_SB_SI <- matrix(c(53, 6, 45, 5), nrow=2,
                    dimnames = list(c("Yes","No"), c("Standard_Bolus","Standard_Infusion")))
oddsratio(vrr_SB_SI)$measure

# ===== KOMPL??KASYON =====
comp_tablo <- table(df$Complication_binary, df$treatment_group)
fisher.test(comp_tablo)

comp_LD_SB <- matrix(c(2, 103, 5, 54), nrow=2,
                     dimnames = list(c("Yes","No"), c("Low_Dose","Standard_Bolus")))
fisher.test(comp_LD_SB)

comp_LD_SI <- matrix(c(2, 103, 4, 46), nrow=2,
                     dimnames = list(c("Yes","No"), c("Low_Dose","Standard_Infusion")))
fisher.test(comp_LD_SI)

comp_SB_SI <- matrix(c(5, 54, 4, 46), nrow=2,
                     dimnames = list(c("Yes","No"), c("Standard_Bolus","Standard_Infusion")))
fisher.test(comp_SB_SI)

# ===== YATI?? =====
adm_tablo <- table(df$Admission, df$treatment_group)
adm_tablo
fisher.test(adm_tablo)

# ===== POST-TREATMENT V??TAL =====
tapply(df$Pulse_Control, df$treatment_group, function(x)
  paste0(round(mean(x, na.rm=TRUE),1)," ?? ",round(sd(x, na.rm=TRUE),1)))
oneway.test(Pulse_Control ~ treatment_group, data=df, var.equal=FALSE)

tapply(df$Control_Systolic_Blood_Pressure, df$treatment_group, function(x)
  paste0(round(mean(x, na.rm=TRUE),1)," ?? ",round(sd(x, na.rm=TRUE),1)))
oneway.test(Control_Systolic_Blood_Pressure ~ treatment_group, data=df, var.equal=FALSE)

tapply(df$Control_MAP, df$treatment_group, function(x)
  paste0(round(mean(x, na.rm=TRUE),1)," ?? ",round(sd(x, na.rm=TRUE),1)))
oneway.test(Control_MAP ~ treatment_group, data=df, var.equal=FALSE)

# ===== LOG??ST??K REGRESYON =====
df_ld <- df[df$treatment_group == "Low_Dose",]
df_ld$VRR_fail <- ifelse(
  df_ld$First_Dose_Ventricular_Rate_Response == 1, 0, 1)

model2 <- glm(VRR_fail ~ Age + Gender + CAD +
                New_Onset_AF + Use_of_Antiarrhytmic,
              data = df_ld, family = binomial)

exp(cbind(OR = coef(model2), confint(model2)))
summary(model2)$coefficients
# ===== ??NF??ZYON K??NET?????? =====
df_inf <- df[df$treatment_group == "Standard_Infusion",]
baseline <- df_inf$Pulse_Admission

cat("150 sn:", sum(df_inf$X.150sec_Pulse < 100, na.rm=TRUE), "/50 =",
    round(sum(df_inf$X.150sec_Pulse < 100, na.rm=TRUE)/50*100,1), "%\n")
cat("300 sn:", sum(df_inf$X.300sec_Pulse < 100, na.rm=TRUE), "/50 =",
    round(sum(df_inf$X.300sec_Pulse < 100, na.rm=TRUE)/50*100,1), "%\n")
cat("450 sn:", sum(df_inf$X.450sec_Pulse < 100, na.rm=TRUE), "/50 =",
    round(sum(df_inf$X.450sec_Pulse < 100, na.rm=TRUE)/50*100,1), "%\n")
cat("600 sn:", sum(df_inf$X.600sec_Pulse < 100, na.rm=TRUE), "/50 =",
    round(sum(df_inf$X.600sec_Pulse < 100, na.rm=TRUE)/50*100,1), "%\n")

t.test(baseline, df_inf$X.150sec_Pulse, paired=TRUE)$p.value
t.test(baseline, df_inf$X.300sec_Pulse, paired=TRUE)$p.value
t.test(baseline, df_inf$X.450sec_Pulse, paired=TRUE)$p.value
t.test(baseline, df_inf$X.600sec_Pulse, paired=TRUE)$p.value

# ===== PSM =====

# LD vs SB
df_LD_SB <- df[df$treatment_group %in% c("Low_Dose","Standard_Bolus"),]
df_LD_SB$treat <- ifelse(df_LD_SB$treatment_group == "Standard_Bolus", 1, 0)

psm_LD_SB <- matchit(treat ~ Age + Gender_bin + CAD_bin +
                       New_Onset_AF_bin + Antiarrhythmic_bin +
                       Pulse_Admission + Admission_SP + Admission_MAP,
                     data    = df_LD_SB,
                     method  = "nearest",
                     distance = "logit",
                     caliper  = 0.2,
                     replace  = FALSE)
summary(psm_LD_SB)$nn
summary(psm_LD_SB, standardize=TRUE)$sum.matched[,3]

matched_LD_SB <- match.data(psm_LD_SB)
vrr_psm_LD_SB <- table(matched_LD_SB$First_Dose_Ventricular_Rate_Response,
                       matched_LD_SB$treatment_group)
m_LD_SB <- matrix(c(vrr_psm_LD_SB[1,"Low_Dose"],
                    vrr_psm_LD_SB[2,"Low_Dose"],
                    vrr_psm_LD_SB[1,"Standard_Bolus"],
                    vrr_psm_LD_SB[2,"Standard_Bolus"]), nrow=2)
fisher.test(m_LD_SB)

# LD vs SI
df_LD_SI <- df[df$treatment_group %in% c("Low_Dose","Standard_Infusion"),]
df_LD_SI$treat <- ifelse(df_LD_SI$treatment_group == "Standard_Infusion", 1, 0)
df_LD_SI$Admission_MAP <- as.numeric(gsub(",",".",df_LD_SI$Admission_MAP))

psm_LD_SI <- matchit(treat ~ Age + Gender_bin + CAD_bin +
                       New_Onset_AF_bin + Antiarrhythmic_bin +
                       Pulse_Admission + Admission_SP + Admission_MAP,
                     data    = df_LD_SI,
                     method  = "nearest",
                     distance = "logit",
                     caliper  = 0.2,
                     replace  = FALSE)
summary(psm_LD_SI)$nn
summary(psm_LD_SI, standardize=TRUE)$sum.matched[,3]

matched_LD_SI <- match.data(psm_LD_SI)
vrr_psm_LD_SI <- table(matched_LD_SI$First_Dose_Ventricular_Rate_Response,
                       matched_LD_SI$treatment_group)
m_LD_SI <- matrix(c(vrr_psm_LD_SI[1,"Low_Dose"],
                    vrr_psm_LD_SI[2,"Low_Dose"],
                    vrr_psm_LD_SI[1,"Standard_Infusion"],
                    vrr_psm_LD_SI[2,"Standard_Infusion"]), nrow=2)
fisher.test(m_LD_SI)

# SB vs SI
df_SB_SI <- df[df$treatment_group %in% c("Standard_Bolus","Standard_Infusion"),]
df_SB_SI$treat <- ifelse(df_SB_SI$treatment_group == "Standard_Infusion", 1, 0)
df_SB_SI$Admission_MAP <- as.numeric(gsub(",",".",df_SB_SI$Admission_MAP))
df_SB_SI$Gender_bin <- ifelse(df_SB_SI$Gender == 1, 1, 0)
df_SB_SI$CAD_bin <- ifelse(df_SB_SI$CAD == 1, 1, 0)
df_SB_SI$New_Onset_AF_bin <- ifelse(df_SB_SI$New_Onset_AF == 1, 1, 0)
df_SB_SI$Antiarrhythmic_bin <- ifelse(df_SB_SI$Use_of_Antiarrhytmic == 1, 1, 0)

psm_SB_SI <- matchit(treat ~ Age + Gender_bin + CAD_bin +
                       New_Onset_AF_bin + Antiarrhythmic_bin +
                       Pulse_Admission + Admission_SP + Admission_MAP,
                     data    = df_SB_SI,
                     method  = "nearest",
                     distance = "logit",
                     caliper  = 0.2,
                     replace  = FALSE)
summary(psm_SB_SI)$nn

matched_SB_SI <- match.data(psm_SB_SI)
vrr_psm_SB_SI <- table(matched_SB_SI$First_Dose_Ventricular_Rate_Response,
                       matched_SB_SI$treatment_group)
m_SB_SI <- matrix(c(vrr_psm_SB_SI[1,"Standard_Bolus"],
                    vrr_psm_SB_SI[2,"Standard_Bolus"],
                    vrr_psm_SB_SI[1,"Standard_Infusion"],
                    vrr_psm_SB_SI[2,"Standard_Infusion"]), nrow=2)
fisher.test(m_SB_SI)

# ===== IPTW =====

iptw <- weightit(treatment_group ~ Age + Gender_bin + CAD_bin +
                   New_Onset_AF_bin + Antiarrhythmic_bin +
                   Pulse_Admission + Admission_SP + Admission_MAP,
                 data      = df,
                 method    = "ps",
                 estimand  = "ATE",
                 stabilize = TRUE)

summary(iptw)
bal.tab(iptw, thresholds = c(m = 0.1))

df$iptw_weights <- iptw$weights
design <- svydesign(ids=~1, weights=~iptw_weights, data=df)

# VRR ??? IPTW
design_LD_SB <- subset(design,
                       treatment_group %in% c("Low_Dose","Standard_Bolus"))
model_LD_SB <- svyglm(VRR_binary ~ treatment_group,
                      design=design_LD_SB, family=quasibinomial)
exp(cbind(OR=coef(model_LD_SB), confint(model_LD_SB)))

design_LD_SI <- subset(design,
                       treatment_group %in% c("Low_Dose","Standard_Infusion"))
model_LD_SI <- svyglm(VRR_binary ~ treatment_group,
                      design=design_LD_SI, family=quasibinomial)
exp(cbind(OR=coef(model_LD_SI), confint(model_LD_SI)))

design_SB_SI <- subset(design,
                       treatment_group %in% c("Standard_Bolus","Standard_Infusion"))
model_SB_SI <- svyglm(VRR_binary ~ treatment_group,
                      design=design_SB_SI, family=quasibinomial)
exp(cbind(OR=coef(model_SB_SI), confint(model_SB_SI)))

# Komplikasyon ??? IPTW
design <- svydesign(ids=~1, weights=~iptw_weights, data=df)

design_LD_SB <- subset(design,
                       treatment_group %in% c("Low_Dose","Standard_Bolus"))
model_comp_LD_SB <- svyglm(Comp_binary ~ treatment_group,
                           design=design_LD_SB, family=quasibinomial)
exp(cbind(OR=coef(model_comp_LD_SB), confint(model_comp_LD_SB)))
summary(model_comp_LD_SB)$coefficients

design_LD_SI <- subset(design,
                       treatment_group %in% c("Low_Dose","Standard_Infusion"))
model_comp_LD_SI <- svyglm(Comp_binary ~ treatment_group,
                           design=design_LD_SI, family=quasibinomial)
exp(cbind(OR=coef(model_comp_LD_SI), confint(model_comp_LD_SI)))
summary(model_comp_LD_SI)$coefficients

design_SB_SI <- subset(design,
                       treatment_group %in% c("Standard_Bolus","Standard_Infusion"))
model_comp_SB_SI <- svyglm(Comp_binary ~ treatment_group,
                           design=design_SB_SI, family=quasibinomial)
exp(cbind(OR=coef(model_comp_SB_SI), confint(model_comp_SB_SI)))
summary(model_comp_SB_SI)$coefficients