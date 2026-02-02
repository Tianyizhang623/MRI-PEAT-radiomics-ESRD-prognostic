library(foreign)
library(tableone)
#训练队列基线表
#输出所有变量名
dput(names(train_new))
#将所有变量定义为allVars
allVars_base <- c("gender", "age_imp", "BMI_imp","dialysis_time_imp", "HTN", "DM", "ACEI", "CCB", 
                  "b_blocker", "diuretic", "statin", "aspirin", "anti_co", 
                  "BNP_imp", "Hb_imp", "HbA1c_imp", "ALB_imp", "TC_imp", "TG_imp", "Ca", "P", "PTH", 
                  "EDVI_imp", "ESVI_imp", "SV", "LVEF_imp", "HR_imp","LVMI_imp", 
                  "GlobalT1_imp", "SeptalT1_imp", "T2_imp", "T2star_imp")
#将分类变量定义为fVars
fVars_base <- c("gender","HTN", "ACEI","CCB", "b_blocker","statin","DM",
                "aspirin","diuretic","anti_co")
#非正态变量
bb_base <- c("dialysis_time_imp","BNP_imp","PTH")
tab1 <- CreateTableOne(vars = allVars_base,strata = "MACE",data = train_new,
                       factorVars = fVars_base,addOverall = T)
tab1 <- print(tab1, nonnormal=bb_base, exact = fVars_base, quote = FALSE,
              noSpaces = T, printToggle = F, showAllLevels = T)
print(tab1)

print(tab1, 
      smd = TRUE,  # 显示标准化差异
      showAllLevels = TRUE,  # 显示所有分类水平
      formatOptions = list(big.mark = ","))
tab1_df <- print(tab1, smd = TRUE, printToggle = FALSE)
colnames(tab1_df)
smd_values <- tab1_df[, "SMD"]
print(smd_values)

#42个PrinRads的相关性分析（Circos Map呈现）
library(tidyverse)
library(corrplot)
install.packages("circlize")
library(circlize)
dput(names(pca_train))
data_jw <- select(pca_train,P1,P2,P3,P4,P5,P6,P7,P8,P9,P10,P11,P12,P13,P14,P15,
                  P16,P17,P18,P19,P20,P21,P22,P23,P24,P25,P26,P27,P28,P29,P30,
                  P31,P32,P33,P34,P35,P36,P37,P38,P39,P40,P41,P42)#选择列

cor_jw<-cor(data_jw)#计算相关性系数
cor_jw

col <- colorRampPalette(c("#BB4444", "#EE9988", "#FFFFFF", "#77AADD", "#4477AA"))
corrplot(cor_jw, method="color", col=col(200))

col_fun = colorRamp2(c(-0.2, 0, 0.2), c("#67BE54", "#FFFFFF", "#F82C2B"))
chordDiagram(cor_jw, grid.col = 1:42, symmetric = TRUE, col = col_fun)
circos.clear()

#Lasso回归降维
install.packages("glmnet")
library(glmnet)
library(survival) #应用生存包中的数据
x<-as.matrix(pca_train[,c(4:45)])
y<-as.matrix(pca_train[,c(2,3)])
class(x)
class(y)
#通过glmnet函数中的设置family参数定义采用的算法模型，比如设置cox
mod <- glmnet(x,y,family = "cox")
##Lasso回归最重要的就是选择合适的λ值，可以通过cv.glmnet函数实现
cvmod <- cv.glmnet(x,y,family="cox") # 交叉验证
cvmod
plot(mod,label = T,lwd=2)
plot(mod,xvar = "lambda",label = T,lwd=2)
plot(cvmod)
#基于该图选择最佳的λ，一般可以采用两个内置函数实现cvmod$lambda.min和 cvmod$lambda.1se
coef.min <- coef(cvmod,s= 0.0625)
coef.min
#选择出P1，P5，P9, P14, P27

#多重插补
library(mice)
vars_to_impute <- c("gender", "age", "BMI","dialysis_time", "HTN", "DM", "ACEI", "CCB", 
                    "b_blocker", "diuretic", "statin", "aspirin", "anti_co", 
                    "BNP", "Hb", "HbA1c", "ALB", "TC", "TG", "Ca", "P", "PTH", 
                    "EDVI", "ESVI", "SV", "LVEF", "CO", "HR","LVMI", 
                    "GlobalT1", "SeptalT1", "T2_mean", "T2star")
imp <- mice(train_new[, vars_to_impute], 
            m = 5, 
            seed = 1234,
            printFlag = FALSE)
train_new_imp = complete(imp,action = 1)
View(train_new_imp)
train_new$age_imp <- train_new_imp$age
train_new$BMI_imp <- train_new_imp$BMI
train_new$dialysis_time_imp <- train_new_imp$dialysis_time
train_new$BNP_imp <- train_new_imp$BNP
train_new$Hb_imp <- train_new_imp$Hb
train_new$HbA1c_imp <- train_new_imp$HbA1c
train_new$ALB_imp <- train_new_imp$ALB
train_new$TC_imp <- train_new_imp$TC
train_new$TG_imp <- train_new_imp$TG
train_new$EDVI_imp <- train_new_imp$EDVI
train_new$ESVI_imp <- train_new_imp$ESVI
train_new$LVEF_imp <- train_new_imp$LVEF
train_new$HR_imp <- train_new_imp$HR
train_new$LVMI_imp <- train_new_imp$LVMI
train_new$GlobalT1_imp <- train_new_imp$GlobalT1
train_new$SeptalT1_imp <- train_new_imp$SeptalT1
train_new$T2_imp <- train_new_imp$T2_mean
train_new$T2star_imp <- train_new_imp$T2star

#univaraite cox regression
library(survival)
library(survminer)

#other variables
res.cox.age <- coxph(Surv(time,MACE)~age_imp, data = train_new)
summary(res.cox.age)
res.cox.BNP <- coxph(Surv(time,MACE)~BNP_per100_imp, data = train_new)
summary(res.cox.BNP)
res.cox.HbA1c <- coxph(Surv(time,MACE)~HbA1c_imp, data = train_new)
summary(res.cox.HbA1c)
res.cox.ALB <- coxph(Surv(time,MACE)~ALB_imp, data = train_new)
summary(res.cox.ALB)
res.cox.EDVI <- coxph(Surv(time, MACE)~EDVI_imp, data = train_new)
summary(res.cox.EDVI)
res.cox.ESVI <- coxph(Surv(time,MACE)~ESVI_imp, data = train_new)
summary(res.cox.ESVI)
res.cox.LVEF <- coxph(Surv(time,MACE)~LVEF_imp, data = train_new)
summary(res.cox.LVEF)
res.cox.LVMI <- coxph(Surv(time,MACE)~LVMI_imp, data = train_new)
summary(res.cox.LVMI)
res.cox.T1 <- coxph(Surv(time, MACE)~GlobalT1_imp, data = train_new)
summary(res.cox.T1)
res.cox.T2 <- coxph(Surv(time, MACE)~T2_imp, data = train_new)
summary(res.cox.T2)
res.cox.T2star <- coxph(Surv(time,MACE)~T2star, data = train_new)
summary(res.cox.T2star)

#PrinRad
res.cox.P1 <- coxph(Surv(time,MACE)~PrinRad1, data = train_new)
summary(res.cox.P1) 
res.cox.P5 <- coxph(Surv(time,MACE)~PrinRad5, data = train_new)
summary(res.cox.P5) 
res.cox.P9 <- coxph(Surv(time,MACE)~PrinRad9, data = train_new)
summary(res.cox.P9) 
res.cox.P14 <- coxph(Surv(time,MACE)~PrinRad14, data = train_new)
summary(res.cox.P14) 
res.cox.P27 <- coxph(Surv(time,MACE)~PrinRad27, data = train_new)
summary(res.cox.P27) 

#和MACE显著相关的PrinRad：P1，P5，P14，P27

#heatmap
library(corrplot)
library(ggplot2)
library(ggpubr)
heatmap<-read.table("heatmap.txt",header=T)
data <- cor(heatmap, method = "pearson")
testRes <- cor.mtest(heatmap, method = "pearson", conf.level = 0.95)
corrplot(data)
corrplot(data, method = "color", 
         tl.col = "black", tl.cex = 0.8, tl.srt = 45, tl.pos = "lt",
         p.mat = testRes$p, diag = T, sig.level = c(0.001, 0.01, 0.05), pch.cex = 0.8,
         insig = 'label_sig', pch.col = 'grey20')
corrplot(data, method = "number", type = "lower",
         tl.col = "n", tl.cex = 0.5, tl.pos = "n",number.cex = 0.6,
         add = T)

#在训练队列中构建临床和MRI models
res.cox.model1 <- coxph(Surv(time,MACE)~age_imp + BNP_per100_imp + HbA1c_imp + ALB_imp, data = train_new)
summary(res.cox.model1)
res.cox.model2 <- coxph(Surv(time,MACE)~LVEF_imp + LVMI_imp + T2star_imp + T2_imp, data = train_new)
summary(res.cox.model2)

# 安装并加载包 #center作为random effect
install.packages("coxme")
library(coxme)
library(survival)
library(rms) # 用于列线图，可选
library(ggplot2) # 用于绘图，可选
train_new$Institution <- as.factor(train_new$Institution)
#校正中心的clinical模型
cli_rand <- coxme(Surv(time, MACE) ~ age_imp + BNP_per100_imp + HbA1c_imp + ALB_imp + (1 | Institution), data = train_new)
# 查看模型摘要
summary(cli_rand)
# 查看固定效应（您关心的预测变量的风险比）
fixef(cli_rand)
exp(fixef(cli_rand)) # 获取风险比(HR)
# 查看随机效应（各中心的随机截距）
ranef(cli_rand)
# 查看随机效应的方差（评估中心间异质性的大小）
VarCorr(cli_rand)
lr_test_cli <- anova(res.cox.model1, cli_rand)
print(lr_test_cli)

#校正中心的MRI模型
mri_rand <- coxme(Surv(time, MACE) ~ LVEF_imp + LVMI_imp + T2star_imp + T2_imp + (1 | Institution), data = train_new)
# 查看模型摘要
summary(mri_rand)
# 查看固定效应（您关心的预测变量的风险比）
fixef(mri_rand)
exp(fixef(mri_rand)) # 获取风险比(HR)
# 查看随机效应（各中心的随机截距）
ranef(mri_rand)
# 查看随机效应的方差（评估中心间异质性的大小）
VarCorr(mri_rand)
lr_test_mri <- anova(res.cox.model2, mri_rand)
print(lr_test_mri)

#提取线性预测值
train_new$points_m1_adj <- predict(cli_rand, 
                                   type = "lp")
train_new$points_m2_adj <- predict(mri_rand, 
                                   type = "lp")
library(rms)
cli_cstat <- rcorr.cens(x = train_new$points_m1_adj, 
                    S = Surv(train_new$time, train_new$MACE))
# 3. 提取结果
cindex_cli <- 1 - cli_cstat["C Index"]  # rcorr.cens输出的是不一致的比例，所以用1减
se_c_cli <- cli_cstat["S.D."] / 2         # 标准误的近似估计
cat("C-index for random-effects clinical model:", round(cindex_cli, 3), "\n")
cat("Standard Error:", round(se_c_cli, 4), "\n")
cat("95% CI:", round(cindex_cli - 1.96*se_c_cli, 3), "to", round(cindex_cli + 1.96*se_c_cli, 3), "\n")

#校正模型的列线图
# 2. 提取校正后的固定效应系数
coef_fixed_cli <- fixef(cli_rand)
# 输出查看
print(coef_fixed_cli)

# 3. 准备 rms 环境
ddist <- datadist(train_new)
options(datadist = 'ddist')

# 4. 使用相同的变量拟合一个“骨架” cph 模型
formula_clinical <- Surv(time, MACE) ~ age_imp + BNP_per100_imp + HbA1c_imp + ALB_imp
clinical_model_for_nomogram <- cph(formula_clinical,
                                   data = train_new,
                                   surv = TRUE,
                                   x = TRUE,
                                   y = TRUE,
                                   init = coef_fixed_cli, # 关键：将校正后的系数作为初始值
                                   iter.max = 0)      # 关键：设置最大迭代次数为0，防止模型重新估计系数

# 5. （可选但重要）手动更新模型的关键组件，使其“认为”这些系数是自己拟合出来的
# 这能确保后续的 predict 和 nomogram 函数正常工作
clinical_model_for_nomogram$coefficients <- coef_fixed_cli
clinical_model_for_nomogram$var <- vcov(cli_rand) # 导入coxme的方差-协方差矩阵（如果可用）
# 如果 vcov(clinical_model_adj) 不可用，可以赋值为一个对角矩阵（作为近似）
# clinical_model_for_nomogram$var <- diag(rep(1, length(coef_fixed))) * 0.01 # 示例

# 6. 现在可以安全地绘制列线图
nomogram_clinical <- nomogram(clinical_model_for_nomogram,
                              fun = function(x) 1 - 0.9^exp(x), # 示例：计算特定时间点的风险
                              funlabel = "Predicted 1-Year MACE Risk",
                              lp = FALSE)
plot(nomogram_clinical)

#临床模型和MRI模型的列线图
#nomogram
library(regplot)
regplot(clinical_model_for_nomogram,
        observation = train_new[4,],
        plots = c("density", "no plot"),
        failtime = c(12, 24, 36),
        points = TRUE,
        odds = F,
        leftlabel = T,
        prfail = TRUE,
        showP = T,
        droplines = T,
        rank = "range",
        interval = "confidence",
        title = "Clinical Model")
regplot(res.cox.model2,
        observation = train_new[4,],
        plots = c("density", "no plot"),
        failtime = c(12, 24, 36),
        points = TRUE,
        odds = F,
        leftlabel = T,
        prfail = TRUE,
        showP = T,
        droplines = T,
        rank = "range",
        interval = "confidence",
        title = "MRI Model")

library(nomogramFormula)
library(survival)
library(rms)

dd <- datadist(train_new)
options(datadist = "dd")

#用cph再次构建临床和MRI模型
coxfit_m1 <- cph(Surv(time, MACE)~age_imp+BNP_per100_imp+HbA1c_imp+ALB_imp, data = train_new, x=T, y=T, surv = T)
coxfit_m2 <- cph(Surv(time, MACE)~LVEF_imp + LVMI_imp + T2star_imp + T2_imp, data = train_new, x=T, y=T, surv = T)

nom_m1 <- nomogram(coxfit_m1,
                   lp = T,
                   fun.at = c(0.95,0.9,0.8,0.7,0.6,0.5,0.4,0.3,0.2,0.1))
results_m1 <- formula_lp(nomogram = nom_m1)
points_m1 <- points_cal(formula = results_m1$formula, lp = coxfit_m1$linear.predictors)

length(points_m1)
head(points_m1)

nom_m2 <- nomogram(coxfit_m2,
                   lp = T,
                   fun.at = c(0.95,0.9,0.8,0.7,0.6,0.5,0.4,0.3,0.2,0.1))
results_m2 <- formula_lp(nomogram = nom_m2)
points_m2 <- points_cal(formula = results_m2$formula, lp = coxfit_m2$linear.predictors)

length(points_m2)
head(points_m2)

library(tidyr)
library(survminer)
train_new$points_m1_adj <- points_m1_adj
res.cut_m1 <- surv_cutpoint(train_new, time = "time", event = "MACE", variables = "points_m1")
res.cat_m1 <- surv_categorize(res.cut_m1)

train_new$points_m2 <- points_m2
res.cut_m2 <- surv_cutpoint(train_new, time = "time", event = "MACE", variables = "points_m2")
res.cat_m2 <- surv_categorize(res.cut_m2)

#计算points_m1 cutpoint
install.packages("survivalROC")
library(survivalROC)
ROC.points_m1 = survivalROC(Stime = train_new$time, status = train_new$MACE,
                            marker = train_new$points_m1, predict.time = 30,
                            method = "KM")
cutoff.points_m1 <- ROC.points_m1$cut.values[which.max(ROC.points_m1$TP - ROC.points_m1$FP)]
cutoff.points_m1

#计算points_m2 cutpoint
library(survivalROC)
ROC.points_m2 = survivalROC(Stime = train_new$time, status = train_new$MACE,
                            marker = train_new$points_m2, predict.time = 30,
                            method = "KM")
cutoff.points_m2 <- ROC.points_m2$cut.values[which.max(ROC.points_m2$TP - ROC.points_m2$FP)]
cutoff.points_m2 #118.5811

train_new$risk_m1 <- NA
summary(train_new$points_m1) #median=112.86 #cutoff=120.8619
train_new$risk_m1[train_new$points_m1 < 120.86] <- 0
train_new$risk_m1[train_new$points_m1 >= 120.86] <- 1

train_new$risk_m2 <- NA
summary(train_new$points_m2) #median=117.5418 #cutoff=118.5811
train_new$risk_m2[train_new$points_m2 < 118.58] <- 0
train_new$risk_m2[train_new$points_m2 >= 118.58] <- 1

# 安装并加载包 #center作为random effect
install.packages("coxme")
library(coxme)
library(survival)
train_new$Institution <- as.factor(train_new$Institution)
cli_EAT_rand <- coxme(Surv(time, MACE) ~ points_m1_adj+PrinRad1+PrinRad5+PrinRad14+PrinRad27 + (1 | Institution), data = train_new)
# 查看模型摘要
summary(cli_EAT_rand)
# 查看固定效应（您关心的预测变量的风险比）
fixef(cli_EAT_rand)
exp(fixef(cli_EAT_rand)) # 获取风险比(HR)
# 查看随机效应（各中心的随机截距）
ranef(cli_EAT_rand)
# 查看随机效应的方差（评估中心间异质性的大小）
VarCorr(cli_EAT_rand)
lr_test_cli_EAT <- anova(multi_clinical_EAT, cli_EAT_rand)
print(lr_test_cli_EAT)

mri_EAT_rand <- coxme(Surv(time, MACE) ~ points_m2_adj+PrinRad1+PrinRad5+PrinRad14+PrinRad27 + (1 | Institution), data = train_new)
# 查看模型摘要
summary(mri_EAT_rand)
# 查看固定效应（您关心的预测变量的风险比）
fixef(mri_EAT_rand)
exp(fixef(mri_EAT_rand)) # 获取风险比(HR)
# 查看随机效应（各中心的随机截距）
ranef(mri_EAT_rand)
# 查看随机效应的方差（评估中心间异质性的大小）
VarCorr(mri_EAT_rand)
lr_test_mri_EAT <- anova(multi_MRI_EAT, mri_EAT_rand)
print(lr_test_mri_EAT)

#在临床和MRI模型中加入PrinRads
multi_clinical_EAT <- coxph(Surv(time, MACE)~points_m1_adj+PrinRad1+PrinRad5+PrinRad14+PrinRad27, data = train_new, id = name)
summary(multi_clinical_EAT)
multi_MRI_EAT <- coxph(Surv(time, MACE)~points_m2_adj+PrinRad1+PrinRad5+PrinRad14+PrinRad27, data = train_new, id=name)
summary(multi_MRI_EAT)
multi_clinical <- coxph(Surv(time, MACE)~points_m1, data = train_new, id = name)
summary(multi_clinical)
multi_MRI <- coxph(Surv(time, MACE)~points_m2, data = train_new, id = name)
summary(multi_MRI)
multi_EAT <- coxph(Surv(time, MACE)~PrinRad1+PrinRad5+PrinRad14+PrinRad27, data = train_new)
summary(multi_EAT)
anova(multi_clinical, multi_clinical_EAT)
anova(multi_MRI, multi_MRI_EAT)

#bootstrap验证PrPEAT-rads HR稳定性
#clinical model
library(boot)
library(survival)

# 1. 定义返回多个系数的函数
boot_func_multi <- function(data, indices) {
  d <- data[indices, ] # Bootstrap重抽样
  # 重新拟合您最终报告的模型
  model <- coxph(Surv(time, MACE) ~ points_m1_adj+PrinRad1+PrinRad5+PrinRad14+PrinRad27, data = d)
  
  # 提取您关心的系数，存储为向量
  coef_vector <- c(
    coef(model)["PrinRad1"],
    coef(model)["PrinRad5"],
    coef(model)["PrinRad27"]
  )
  names(coef_vector) <- c("beta_PrinRad1", "beta_PrinRad5", "beta_PrinRad27")
  return(coef_vector)
}

# 2. 运行Bootstrap（假设您的训练队列数据框名为 train_data）
set.seed(123) # 确保结果可重复
boot_results_multi <- boot(train_new, boot_func_multi, R = 1000)

# 3. 查看结果
print(boot_results_multi)

# 4. 为每个系数分别计算Bootstrap置信区间
boot.ci(boot_results_multi, index = 1, type = "perc") 
boot.ci(boot_results_multi, index = 2, type = "perc") 
boot.ci(boot_results_multi, index = 3, type = "perc") 

# 计算HR的Bootstrap置信区间#PrinRad1
hr_lower <- exp(-0.0398)  #0.961
hr_upper <- exp(0.0129)  #1.013

# 计算HR的Bootstrap置信区间#PrinRad5
hr_lower <- exp(-0.1219)  #0.885
hr_upper <- exp(-0.0264)  #0.974

# 计算HR的Bootstrap置信区间#PrinRad27
hr_lower <- exp(-0.0842)  #0.919
hr_upper <- exp(0.3492) #1.418

# 1. 从Bootstrap结果中提取系数分布
beta_prinrad1 <- boot_results_multi$t[, 1] # 1000个PrinRad1系数
beta_prinrad5 <- boot_results_multi$t[, 2] # 1000个PrinRad5系数
beta_prinrad27 <- boot_results_multi$t[, 3] # 1000个PrinRad27系数

# 2. 计算每个特征的Bootstrap HR中位数（点估计）
hr_prinrad1_median <- exp(median(beta_prinrad1, na.rm = TRUE))
hr_prinrad5_median <- exp(median(beta_prinrad5, na.rm = TRUE))
hr_prinrad27_median <- exp(median(beta_prinrad27, na.rm = TRUE))

# MRI model
#bootstrap验证PrPEAT-rads HR稳定性
library(boot)
library(survival)

# 1. 定义返回多个系数的函数
boot_func_multi <- function(data, indices) {
  d <- data[indices, ] # Bootstrap重抽样
  # 重新拟合您最终报告的模型
  model <- coxph(Surv(time, MACE) ~ points_m2_adj+PrinRad1+PrinRad5+PrinRad14+PrinRad27, data = d)
  
  # 提取您关心的系数，存储为向量
  coef_vector <- c(
    coef(model)["PrinRad1"],
    coef(model)["PrinRad5"],
    coef(model)["PrinRad27"]
  )
  names(coef_vector) <- c("beta_PrinRad1", "beta_PrinRad5", "beta_PrinRad27")
  return(coef_vector)
}

# 2. 运行Bootstrap（假设您的训练队列数据框名为 train_data）
set.seed(123) # 确保结果可重复
boot_results_multi <- boot(train_new, boot_func_multi, R = 1000)

# 3. 查看结果
print(boot_results_multi)

# 1. 从Bootstrap结果中提取系数分布
beta_prinrad1 <- boot_results_multi$t[, 1] # 1000个PrinRad1系数
beta_prinrad5 <- boot_results_multi$t[, 2] # 1000个PrinRad5系数
beta_prinrad27 <- boot_results_multi$t[, 3] # 1000个PrinRad27系数

# 2. 计算每个特征的Bootstrap HR中位数（点估计）
hr_prinrad1_median <- exp(median(beta_prinrad1, na.rm = TRUE))
hr_prinrad5_median <- exp(median(beta_prinrad5, na.rm = TRUE))
hr_prinrad27_median <- exp(median(beta_prinrad27, na.rm = TRUE))

# 4. 为每个系数分别计算Bootstrap置信区间
boot.ci(boot_results_multi, index = 1, type = "perc") 
boot.ci(boot_results_multi, index = 2, type = "perc") 
boot.ci(boot_results_multi, index = 3, type = "perc") 

# 计算HR的Bootstrap置信区间#PrinRad1
hr_lower <- exp(-0.0490)  #0.952
hr_upper <- exp(-0.0055)  #0.994

# 计算HR的Bootstrap置信区间#PrinRad5
hr_lower <- exp(-0.1150)  #0.891
hr_upper <- exp(-0.0177)  #0.982

# 计算HR的Bootstrap置信区间#PrinRad27
hr_lower <- exp(-0.0297)  #0.971
hr_upper <- exp(0.4409) #1.554

#校准曲线和Brier分数
library(rms)
library(survival)
library(ggplot2)
dd <- datadist(train_new)
options(datadist='dd')

#临床模型校准曲线
model_cli_train <- cph(Surv(time,MACE)~age_imp + BNP_per100_imp + HbA1c_imp + ALB_imp,
                       data=train_new,
                       time.inc = 30,
                       surv = TRUE,
                       x=TRUE,y=TRUE)
cal_cli_train <- calibrate(model_cli_train,
                           u=30,B=500,
                           m=35,
                           cmethod = "KM")
plot(cal_cli_train, riskdist = F, subtitles = F)
#计算校准曲线截距和斜率
library(rms)
library(survival)
val_cli_train <- validate(model_cli_train,
                    method = "boot",
                    B = 200,        # Bootstrap次数，建议200-500
                    dxy = TRUE,     # 计算Dxy (与C-index相关)
                    pr = FALSE,     # 不计算比例风险假设检验
                    u = 30)  
# 2. 计算在时间点30的预测风险（使用 survest）
pred_survival1 <- survest(model_cli_train, newdata = train_new, times = 30)$surv
pred_risk1 <- 1 - pred_survival1
mean_pred_risk1 <- mean(pred_risk1, na.rm = TRUE)

# 3. 计算在时间点30的观测风险（KM估计）
km_fit_train <- survfit(Surv(time, MACE) ~ 1, data = train_new)
km_summary_train <- summary(km_fit_train, times = 30)

# 检查是否有在时间点30的KM估计
if (length(km_summary_train$surv) == 0) {
  # 如果没有精确在30的估计，使用最接近的时间点
  # 或者使用以下方法插值
  cat("Warning: No KM estimate exactly at time 30. Using available estimates.\n")
  # 方法：获取所有时间点的KM估计
  km_times_train <- km_fit$time
  km_surv_train <- km_fit$surv
  # 找到最接近30的时间点
  closest_time_train <- km_times_train[which.min(abs(km_times_train - 30))]
  closest_idx_train <- which(km_times_train == closest_time_train)
  observed_risk_train <- 1 - km_surv_train[closest_idx_train]
  cat("Using KM estimate at time", closest_time_train, "months\n")
} else {
  observed_risk_train <- 1 - km_summary_train$surv
}

# 4. 计算校准截距
cal_intercept1 <- observed_risk_train - (corrected_slope * mean_pred_risk1)

# 5. 输出结果
cat("\n=== Calibration Metrics at 30 Months ===\n")
cat("Mean predicted risk:", round(mean_pred_risk1, 3), "\n")
cat("Observed risk (KM):", round(observed_risk_train, 3), "\n")
cat("Corrected calibration slope (β):", round(corrected_slope, 3), "\n")
cat("Calibration intercept (α):", round(cal_intercept1, 3), "\n")

#MRI模型校准曲线
model_mri_train <- cph(Surv(time,MACE)~ LVEF_imp + LVMI_imp + T2star_imp + T2_imp,
                       data=train_new,
                       time.inc = 30,
                       surv = TRUE,
                       x=TRUE,y=TRUE)
cal_mri_train <- calibrate(model_mri_train,
                           u=30,B=500,
                           m=35,
                           cmethod = "KM")
plot(cal_mri_train, riskdist = F, subtitles = F)

#计算校准曲线截距和斜率
val_mri_train <- validate(model_mri_train,
                          method = "boot",
                          B = 200,        # Bootstrap次数，建议200-500
                          dxy = TRUE,     # 计算Dxy (与C-index相关)
                          pr = FALSE,     # 不计算比例风险假设检验
                          u = 30)  
corrected_slope_index2 <- which(rownames(val_mri_train) == "Slope" | rownames(val_mri_train) == "Corrected Slope")
if(length(corrected_slope_index2) > 0) {
  corrected_slope2 <- val_mri_train[corrected_slope_index2, "index.corrected"]
  cat("Corrected Calibration Slope (Bootstrap):", round(corrected_slope2, 3), "\n")
  cat("Interpretation: A slope of", round(corrected_slope2, 3), 
      "indicates", ifelse(corrected_slope2 < 1, "some overfitting (predictions may need shrinkage).", 
                          "good calibration (close to 1)."), "\n")
} else {
  cat("Slope not found in validation output. Trying alternative method...\n")
}
# 2. 计算在时间点30的预测风险（使用 survest）
pred_survival2 <- survest(model_mri_train, newdata = train_new, times = 30)$surv
pred_risk2 <- 1 - pred_survival2
mean_pred_risk2 <- mean(pred_risk2, na.rm = TRUE)

# 3. 计算在时间点30的观测风险（KM估计）
km_fit_train <- survfit(Surv(time, MACE) ~ 1, data = train_new)
km_summary_train <- summary(km_fit_train, times = 30)

# 检查是否有在时间点30的KM估计
if (length(km_summary_train$surv) == 0) {
  # 如果没有精确在30的估计，使用最接近的时间点
  # 或者使用以下方法插值
  cat("Warning: No KM estimate exactly at time 30. Using available estimates.\n")
  # 方法：获取所有时间点的KM估计
  km_times_train <- km_fit$time
  km_surv_train <- km_fit$surv
  # 找到最接近30的时间点
  closest_time_train <- km_times_train[which.min(abs(km_times_train - 30))]
  closest_idx_train <- which(km_times_train == closest_time_train)
  observed_risk_train <- 1 - km_surv_train[closest_idx_train]
  cat("Using KM estimate at time", closest_time_train, "months\n")
} else {
  observed_risk_train <- 1 - km_summary_train$surv
}

# 4. 计算校准截距
cal_intercept2 <- observed_risk_train - (corrected_slope2 * mean_pred_risk2)

# 5. 输出结果
cat("\n=== Calibration Metrics at 30 Months ===\n")
cat("Mean predicted risk:", round(mean_pred_risk2, 3), "\n")
cat("Observed risk (KM):", round(observed_risk_train, 3), "\n")
cat("Corrected calibration slope (β):", round(corrected_slope2, 3), "\n")
cat("Calibration intercept (α):", round(cal_intercept2, 3), "\n")

#临床+EAT模型校准曲线
clinical_EAT <- cph(Surv(time, MACE)~points_m1 + PrinRad1 + PrinRad5 + PrinRad14 + PrinRad27,
                    data = train_new,
                    time.inc = 30,
                    surv = TRUE,
                    x = T, y = T)
cal_cli_EAT <- calibrate(clinical_EAT,
                         u=30,B=500,
                         m=35,
                         cmethod = "KM")
plot(cal_cli_EAT, riskdist = F, subtitles = F)

#calibration curve斜率和截距
val_cli_EAT_train <- validate(clinical_EAT,
                          method = "boot",
                          B = 200,        # Bootstrap次数，建议200-500
                          dxy = TRUE,     # 计算Dxy (与C-index相关)
                          pr = FALSE,     # 不计算比例风险假设检验
                          u = 30)  
corrected_slope_index3 <- which(rownames(val_cli_EAT_train) == "Slope" | rownames(val_cli_EAT_train) == "Corrected Slope")
if(length(corrected_slope_index3) > 0) {
  corrected_slope3 <- val_cli_EAT_train[corrected_slope_index3, "index.corrected"]
  cat("Corrected Calibration Slope (Bootstrap):", round(corrected_slope3, 3), "\n")
  cat("Interpretation: A slope of", round(corrected_slope3, 3), 
      "indicates", ifelse(corrected_slope3 < 1, "some overfitting (predictions may need shrinkage).", 
                          "good calibration (close to 1)."), "\n")
} else {
  cat("Slope not found in validation output. Trying alternative method...\n")
}
# 2. 计算在时间点30的预测风险（使用 survest）
pred_survival3 <- survest(clinical_EAT, newdata = train_new, times = 30)$surv
pred_risk3 <- 1 - pred_survival3
mean_pred_risk3 <- mean(pred_risk3, na.rm = TRUE)

# 3. 计算在时间点30的观测风险（KM估计）
km_fit_train <- survfit(Surv(time, MACE) ~ 1, data = train_new)
km_summary_train <- summary(km_fit_train, times = 30)

# 检查是否有在时间点30的KM估计
if (length(km_summary_train$surv) == 0) {
  # 如果没有精确在30的估计，使用最接近的时间点
  # 或者使用以下方法插值
  cat("Warning: No KM estimate exactly at time 30. Using available estimates.\n")
  # 方法：获取所有时间点的KM估计
  km_times_train <- km_fit$time
  km_surv_train <- km_fit$surv
  # 找到最接近30的时间点
  closest_time_train <- km_times_train[which.min(abs(km_times_train - 30))]
  closest_idx_train <- which(km_times_train == closest_time_train)
  observed_risk_train <- 1 - km_surv_train[closest_idx_train]
  cat("Using KM estimate at time", closest_time_train, "months\n")
} else {
  observed_risk_train <- 1 - km_summary_train$surv
}

# 4. 计算校准截距
cal_intercept3 <- observed_risk_train - (corrected_slope3 * mean_pred_risk3)

# 5. 输出结果
cat("\n=== Calibration Metrics at 30 Months ===\n")
cat("Mean predicted risk:", round(mean_pred_risk3, 3), "\n")
cat("Observed risk (KM):", round(observed_risk_train, 3), "\n")
cat("Corrected calibration slope (β):", round(corrected_slope3, 3), "\n")
cat("Calibration intercept (α):", round(cal_intercept3, 3), "\n")

#MRI+EAT模型校准曲线
mri_EAT <- cph(Surv(time, MACE)~points_m2 + PrinRad1 + PrinRad5 + PrinRad14 + PrinRad27,
               data = train_new,
               time.inc = 30,
               surv = TRUE,
               x = T, y = T)
cal_mri_EAT <- calibrate(mri_EAT,
                         u=30,B=500,
                         m=35,
                         cmethod = "KM")
plot(cal_mri_EAT, riskdist = F, subtitles = F)

#calibration curve斜率和截距
val_mri_EAT_train <- validate(mri_EAT,
                              method = "boot",
                              B = 200,        # Bootstrap次数，建议200-500
                              dxy = TRUE,     # 计算Dxy (与C-index相关)
                              pr = FALSE,     # 不计算比例风险假设检验
                              u = 30)  
corrected_slope_index4 <- which(rownames(val_mri_EAT_train) == "Slope" | rownames(val_mri_EAT_train) == "Corrected Slope")
if(length(corrected_slope_index4) > 0) {
  corrected_slope4 <- val_mri_EAT_train[corrected_slope_index4, "index.corrected"]
  cat("Corrected Calibration Slope (Bootstrap):", round(corrected_slope4, 3), "\n")
  cat("Interpretation: A slope of", round(corrected_slope4, 3), 
      "indicates", ifelse(corrected_slope4 < 1, "some overfitting (predictions may need shrinkage).", 
                          "good calibration (close to 1)."), "\n")
} else {
  cat("Slope not found in validation output. Trying alternative method...\n")
}
# 2. 计算在时间点30的预测风险（使用 survest）
pred_survival4 <- survest(mri_EAT, newdata = train_new, times = 30)$surv
pred_risk4 <- 1 - pred_survival4
mean_pred_risk4 <- mean(pred_risk4, na.rm = TRUE)

# 3. 计算在时间点30的观测风险（KM估计）
km_fit_train <- survfit(Surv(time, MACE) ~ 1, data = train_new)
km_summary_train <- summary(km_fit_train, times = 30)

# 检查是否有在时间点30的KM估计
if (length(km_summary_train$surv) == 0) {
  # 如果没有精确在30的估计，使用最接近的时间点
  # 或者使用以下方法插值
  cat("Warning: No KM estimate exactly at time 30. Using available estimates.\n")
  # 方法：获取所有时间点的KM估计
  km_times_train <- km_fit$time
  km_surv_train <- km_fit$surv
  # 找到最接近30的时间点
  closest_time_train <- km_times_train[which.min(abs(km_times_train - 30))]
  closest_idx_train <- which(km_times_train == closest_time_train)
  observed_risk_train <- 1 - km_surv_train[closest_idx_train]
  cat("Using KM estimate at time", closest_time_train, "months\n")
} else {
  observed_risk_train <- 1 - km_summary_train$surv
}

# 4. 计算校准截距
cal_intercept4 <- observed_risk_train - (corrected_slope4 * mean_pred_risk4)

# 5. 输出结果
cat("\n=== Calibration Metrics at 30 Months ===\n")
cat("Mean predicted risk:", round(mean_pred_risk4, 3), "\n")
cat("Observed risk (KM):", round(observed_risk_train, 3), "\n")
cat("Corrected calibration slope (β):", round(corrected_slope4, 3), "\n")
cat("Calibration intercept (α):", round(cal_intercept4, 3), "\n")

#EAT模型校准曲线
model_EAT <- cph(Surv(time, MACE)~PrinRad1 + PrinRad5 + PrinRad14 + PrinRad27,
                 data = train_new,
                 time.inc = 30,
                 surv = TRUE,
                 x = T, y = T)
cal_model_EAT <- calibrate(model_EAT,
                           u = 30, B = 500,
                           m = 35,
                           cmethod = "KM")
plot(cal_model_EAT, riskdist = F, subtitles = F)

#Brier评分
library(riskRegression)
library(survival)
library(ggplot2)
library(dplyr)
library(pec)

#构建Cox回归模型
multi_clinical_EAT <- coxph(Surv(time, MACE)~points_m1_adj+PrinRad1+PrinRad5+PrinRad14+PrinRad27, data = train_new, x = TRUE)
summary(multi_clinical_EAT)
multi_MRI_EAT <- coxph(Surv(time, MACE)~points_m2_adj+PrinRad1+PrinRad5+PrinRad14+PrinRad27, data = train_new, x = TRUE)
summary(multi_MRI_EAT)
multi_clinical <- coxph(Surv(time, MACE)~points_m1_adj, data = train_new, x = TRUE)
summary(multi_clinical)
multi_MRI <- coxph(Surv(time, MACE)~points_m2_adj, data = train_new, x = TRUE)
summary(multi_MRI)
multi_EAT <- coxph(Surv(time, MACE)~PrinRad1+PrinRad5+PrinRad14+PrinRad27, data = train_new, x = TRUE)
summary(multi_EAT)

#计算积分Brier分数
models_train <- list(
  "Null" = coxph(Surv(time, MACE) ~ 1, data = train_new, x = TRUE, y = TRUE),
  "Cox_cli" = coxph(Surv(time, MACE) ~ points_m1, data = train_new, x = TRUE, y = TRUE),
  "Cox_mri" = coxph(Surv(time, MACE) ~ points_m2, data = train_new, x = TRUE, y = TRUE),
  "Cox_cli_EAT" = coxph(Surv(time, MACE)~points_m1+PrinRad1+PrinRad5+PrinRad14+PrinRad27, data = train_new, x = TRUE, y = TRUE),
  "Cox_mri_EAT" = coxph(Surv(time, MACE)~points_m2+PrinRad1+PrinRad5+PrinRad14+PrinRad27, data = train_new, x = TRUE, y = TRUE)
)
pec_results_train <- pec(models_train, formula = Surv(time, MACE) ~ 1, data = train_new)
ibs_scores_train <- crps(pec_results_train)

print("积分Brier分数比较:")
print(ibs_scores_train)

#计算IBS的95%置信区间
library(survival)
library(pec)
library(boot)

set.seed(123)  # 设置随机种子保证结果可重复
B <- 1000  # bootstrap次数，根据计算资源可以调整

# 定义计算IBS的函数
calc_ibs_boot <- function(data, indices) {
  # 1. 创建bootstrap样本
  boot_data <- data[indices, ]
  
  # 2. 在bootstrap样本上拟合模型
  models_boot <- list(
    "Null" = coxph(Surv(time, MACE) ~ 1, data = boot_data, x = TRUE, y = TRUE),
    "Cox_cli" = coxph(Surv(time, MACE) ~ points_m1, data = boot_data, x = TRUE, y = TRUE),
    "Cox_mri" = coxph(Surv(time, MACE) ~ points_m2, data = boot_data, x = TRUE, y = TRUE),
    "Cox_cli_EAT" = coxph(Surv(time, MACE)~points_m1+PrinRad1+PrinRad5+PrinRad14+PrinRad27, 
                          data = boot_data, x = TRUE, y = TRUE),
    "Cox_mri_EAT" = coxph(Surv(time, MACE)~points_m2+PrinRad1+PrinRad5+PrinRad14+PrinRad27, 
                          data = boot_data, x = TRUE, y = TRUE)
  )
  
  # 3. 计算PEC和IBS
  pec_boot <- tryCatch({
    pec(models_boot, formula = Surv(time, MACE) ~ 1, data = boot_data)
  }, error = function(e) {
    return(NULL)
  })
  
  if(is.null(pec_boot)) return(rep(NA, length(models_boot)))
  
  # 4. 提取IBS值
  ibs_boot <- crps(pec_boot)
  
  # 根据你的输出结构提取IBS值
  # 注意：需要根据实际的列名调整
  if("IBS" %in% colnames(ibs_boot)) {
    return(as.numeric(ibs_boot[, "IBS"]))
  } else if("Brier" %in% colnames(ibs_boot)) {
    return(as.numeric(ibs_boot[, "Brier"]))
  } else {
    return(as.numeric(ibs_boot[, 1]))  # 默认取第一列
  }
}

# 执行bootstrap
boot_results <- boot::boot(
  data = train_new,
  statistic = calc_ibs_boot,
  R = B,
  parallel = "multicore",  # 如果支持并行，可以加速计算
  ncpus = parallel::detectCores() - 1
)

# 输出结果
cat("=== IBS的95% Bootstrap置信区间 ===\n\n")

for(i in 1:length(models_train)) {
  model_name <- names(models_train)[i]
  
  # 获取原始IBS值
  original_ibs <- ibs_scores_train[model_name, ]
  if(is.matrix(original_ibs) || is.data.frame(original_ibs)) {
    # 如果是矩阵/数据框，提取数值
    original_ibs <- as.numeric(original_ibs[1, 1])
  }
  
  # 获取bootstrap样本
  boot_samples <- boot_results$t[, i]
  boot_samples <- boot_samples[!is.na(boot_samples)]  # 移除NA值
  
  # 计算置信区间（百分位数法）
  ci_percentile <- quantile(boot_samples, probs = c(0.025, 0.975), na.rm = TRUE)
  
  # 计算置信区间（BCa法 - 更精确）
  ci_bca <- tryCatch({
    boot::boot.ci(boot_results, type = "bca", index = i)$bca[4:5]
  }, error = function(e) {
    return(c(NA, NA))
  })
  
  # 计算均值和标准误
  mean_boot <- mean(boot_samples, na.rm = TRUE)
  se_boot <- sd(boot_samples, na.rm = TRUE) / sqrt(length(boot_samples))
  
  cat(sprintf("模型: %s\n", model_name))
  cat(sprintf("  原始IBS: %.4f\n", original_ibs))
  cat(sprintf("  Bootstrap均值: %.4f\n", mean_boot))
  cat(sprintf("  Bootstrap标准误: %.4f\n", se_boot))
  cat(sprintf("  95%% 百分位数CI: [%.4f, %.4f]\n", 
              ci_percentile[1], ci_percentile[2]))
  
  if(!any(is.na(ci_bca))) {
    cat(sprintf("  95%% BCa CI: [%.4f, %.4f]\n", ci_bca[1], ci_bca[2]))
  }
  cat("\n")
}

# 计算Brier评分 #training cohort, clinical + EAT
bs_train_cli_EAT <- Score(
  list("Multi_Cox" = multi_clinical_EAT),         # 模型列表
  formula = Surv(time, MACE) ~ 1,      # 公式
  data = train_new,                           # 数据
  times = c(12,18,24,30,36),    # 时间点
  summary = "ipa",                       # 解释变异百分比
  metrics = "Brier",
  plots = "calibration")
# 查看详细结果
print(bs_train_cli_EAT)
summary(bs_train_cli_EAT)
# 提取Brier评分表格
bs_train_cli_EAT_table <- bs_train_cli_EAT$Brier$score
print(bs_train_cli_EAT_table)me
# 绘制Brier评分图
plotBrier(bs_train_cli_EAT)
# 提取特定模型的数据
model_data1 <- bs_train_cli_EAT_table[bs_train_cli_EAT_table$model == "Multi_Cox", c("times", "Brier", "se")]
print(model_data1)
#创建绘图数据
plot_train_cli_EAT <- data.frame(
  Time = model_data1$times,
  Brier_Score = model_data1$Brier,
  SE = model_data1$se
)
print(plot_train_cli_EAT)
#绘制图形
ggplot(plot_train_cli_EAT, aes(x = Time, y = Brier_Score)) +
  geom_line(color = "blue", size = 1.2) +
  geom_point(color = "red", size = 3) +
  geom_errorbar(aes(ymin = Brier_Score - 1.96 * SE, 
                    ymax = Brier_Score + 1.96 * SE), 
                width = 0.7, color = "darkblue", alpha = 0.7) +
  labs(title = "Brier Score for Clinical+EAT Model",
       x = "Time (Months)", 
       y = "Brier Score") +
  theme_minimal()

# 计算Brier评分 #training cohort, MRI + EAT
bs_train_mri_EAT <- Score(
  list("Multi_Cox" = multi_MRI_EAT),         # 模型列表
  formula = Surv(time, MACE) ~ 1,      # 公式
  data = train_new,                           # 数据
  times = c(12,18,24,30,36),    # 时间点
  summary = "ipa",                       # 解释变异百分比
  metrics = "Brier",
  plots = "calibration")
# 查看详细结果
print(bs_train_mri_EAT)
summary(bs_train_mri_EAT)
# 提取Brier评分表格
bs_train_mri_EAT_table <- bs_train_mri_EAT$Brier$score
print(bs_train_mri_EAT_table)
# 绘制Brier评分图
plotBrier(bs_train_mri_EAT)
# 提取特定模型的数据
model_data2 <- bs_train_mri_EAT_table[bs_train_mri_EAT_table$model == "Multi_Cox", c("times", "Brier", "se")]
print(model_data2)
#创建绘图数据
plot_train_mri_EAT <- data.frame(
  Time = model_data2$times,
  Brier_Score = model_data2$Brier,
  SE = model_data2$se
)
print(plot_train_mri_EAT)
#绘制图形
ggplot(plot_train_mri_EAT, aes(x = Time, y = Brier_Score)) +
  geom_line(color = "blue", size = 1.2) +
  geom_point(color = "red", size = 3) +
  geom_errorbar(aes(ymin = Brier_Score - 1.96 * SE, 
                    ymax = Brier_Score + 1.96 * SE), 
                width = 0.7, color = "darkblue", alpha = 0.7) +
  labs(title = "Brier Score for MRI+EAT Model",
       x = "Time (Months)", 
       y = "Brier Score") +
  theme_minimal()

# 计算Brier评分 #training cohort, Clinical variables
bs_train_cli <- Score(
  list("Multi_Cox" = multi_clinical),         # 模型列表
  formula = Surv(time, MACE) ~ 1,      # 公式
  data = train_new,                           # 数据
  times = c(12,18,24,30,36),    # 时间点
  summary = "ipa",                       # 解释变异百分比
  metrics = "Brier",
  plots = "calibration")
# 查看详细结果
print(bs_train_cli)
summary(bs_train_cli)
# 提取Brier评分表格
bs_train_cli_table <- bs_train_cli$Brier$score
print(bs_train_cli_table)
# 绘制Brier评分图
plotBrier(bs_train_cli)
# 提取特定模型的数据
model_data3 <- bs_train_cli_table[bs_train_cli_table$model == "Multi_Cox", c("times", "Brier", "se")]
print(model_data3)
#创建绘图数据
plot_train_cli <- data.frame(
  Time = model_data3$times,
  Brier_Score = model_data3$Brier,
  SE = model_data3$se
)
print(plot_train_cli)
#绘制图形
ggplot(plot_train_cli, aes(x = Time, y = Brier_Score)) +
  geom_line(color = "blue", size = 1.2) +
  geom_point(color = "red", size = 3) +
  geom_errorbar(aes(ymin = Brier_Score - 1.96 * SE, 
                    ymax = Brier_Score + 1.96 * SE), 
                width = 0.7, color = "darkblue", alpha = 0.7) +
  labs(title = "Brier Score for Clinical Model",
       x = "Time (Months)", 
       y = "Brier Score") +
  theme_minimal()

# 计算Brier评分 #training cohort, MRI
bs_train_mri <- Score(
  list("Multi_Cox" = multi_MRI),         # 模型列表
  formula = Surv(time, MACE) ~ 1,      # 公式
  data = train_new,                           # 数据
  times = c(12,18,24,30,36),    # 时间点
  summary = "ipa",                       # 解释变异百分比
  metrics = "Brier",
  plots = "calibration")
# 查看详细结果
print(bs_train_mri)
summary(bs_train_mri)
# 提取Brier评分表格
bs_train_mri_table <- bs_train_mri$Brier$score
print(bs_train_mri_table)
# 绘制Brier评分图
plotBrier(bs_train_mri)
# 提取特定模型的数据
model_data4 <- bs_train_mri_table[bs_train_mri_table$model == "Multi_Cox", c("times", "Brier", "se")]
print(model_data4)
#创建绘图数据
plot_train_mri <- data.frame(
  Time = model_data4$times,
  Brier_Score = model_data4$Brier,
  SE = model_data4$se
)
print(plot_train_mri)
#绘制图形
ggplot(plot_train_mri, aes(x = Time, y = Brier_Score)) +
  geom_line(color = "blue", size = 1.2) +
  geom_point(color = "red", size = 3) +
  geom_errorbar(aes(ymin = Brier_Score - 1.96 * SE, 
                    ymax = Brier_Score + 1.96 * SE), 
                width = 0.7, color = "darkblue", alpha = 0.7) +
  labs(title = "Brier Score for MRI Model",
       x = "Time (Months)", 
       y = "Brier Score") +
  theme_minimal()

# 计算Brier评分 #training cohort, EAT
bs_train_EAT <- Score(
  list("Multi_Cox" = multi_EAT),         # 模型列表
  formula = Surv(time, MACE) ~ 1,      # 公式
  data = train_new,                           # 数据
  times = c(12,18,24,30,36),    # 时间点
  summary = "ipa",                       # 解释变异百分比
  metrics = "Brier",
  plots = "calibration")
# 查看详细结果
print(bs_train_EAT)
summary(bs_train_EAT)
# 提取Brier评分表格
bs_train_EAT_table <- bs_train_EAT$Brier$score
print(bs_train_EAT_table)
# 绘制Brier评分图
plotBrier(bs_train_EAT)
# 提取特定模型的数据
model_data5 <- bs_train_EAT_table[bs_train_EAT_table$model == "Multi_Cox", c("times", "Brier", "se")]
print(model_data5)
#创建绘图数据
plot_train_EAT <- data.frame(
  Time = model_data5$times,
  Brier_Score = model_data5$Brier,
  SE = model_data5$se
)
print(plot_train_EAT)
#绘制图形
ggplot(plot_train_EAT, aes(x = Time, y = Brier_Score)) +
  geom_line(color = "blue", size = 1.2) +
  geom_point(color = "red", size = 3) +
  geom_errorbar(aes(ymin = Brier_Score - 1.96 * SE, 
                    ymax = Brier_Score + 1.96 * SE), 
                width = 20, color = "darkblue", alpha = 0.7) +
  labs(title = "Brier Score for MRI Model",
       x = "Time (Months)", 
       y = "Brier Score") +
  theme_minimal()

#ROC curves
library(timeROC)
library(survival)
train_new$lp_cl <- predict(multi_clinical, newdata = train_new, type = "lp")
train_new$lp_mr <- predict(multi_MRI, newdata = train_new, type = "lp")
train_new$lp_eat <- predict(multi_EAT, newdata = train_new, type = "lp")
train_new$lp_cl_eat <- predict(multi_clinical_EAT, newdata = train_new, type = "lp")
train_new$lp_mr_eat <- predict(multi_MRI_EAT, newdata = train_new, type = "lp")

#临床模型,EAT模型，临床+EAT对比
ROC.cl <- timeROC(T = train_new$time,
                  delta = train_new$MACE,   
                  marker = train_new$lp_cl,   
                  cause=1,                
                  weighting="marginal",   
                  times=30,
                  ROC = TRUE,
                  iid = TRUE)
ROC.cl_eat <- timeROC(T=train_new$time,
                      delta=train_new$MACE,   
                      marker=train_new$lp_cl_eat,   
                      cause=1,                
                      weighting="marginal",   
                      times=30,
                      ROC = TRUE,
                      iid = TRUE)
par(bg = "#F0F8FF")
plot(1, type = "n", 
     xlim = c(0, 1), ylim = c(0, 1),
     xlab = "1 - Specificity", 
     ylab = "Sensitivity",
     main = "ROC Curve at 30 months",
     cex.lab = 1.2, font.lab = 2)
abline(0, 1, col = "gray", lty = 2)
plot(ROC.cl, time = 30, col="#0000BB", lwd=2, title = F)
plot(ROC.cl_eat, time = 30, col="#E41A1C", lwd=2, add = T)
legend("bottomright",
       c(paste0("Clinical Risk: ",round(ROC.cl[["AUC"]][2],3)),
         paste0("Clinical+EAT Risk: ",round(ROC.cl_eat[["AUC"]][2],3))),
       col=c("#0000BB","#E41A1C"),
       lty=1, lwd=2,bty = "n")

#MRI模型,EAT模型，MRI+EAT对比
ROC.mr <- timeROC(T = train_new$time,
                  delta = train_new$MACE,   
                  marker = train_new$lp_mr,   
                  cause = 1,                
                  weighting = "marginal",   
                  times = 30,
                  ROC = TRUE,
                  iid = TRUE)

ROC.mr_eat <- timeROC(T = train_new$time,
                      delta = train_new$MACE,   
                      marker = train_new$lp_mr_eat,   
                      cause = 1,                
                      weighting = "marginal",   
                      times = 30,
                      ROC = TRUE,
                      iid = TRUE)
plot(ROC.mr, time = 30, col="#0000BB", lwd=2, title = "")
plot(ROC.mr_eat, time = 30, col="#E41A1C", lwd=2, add = T)
legend("bottomright",
       c(paste0("MRI Risk: ",round(ROC.mr[["AUC"]][2],3)),
         paste0("MRI+EAT Risk: ",round(ROC.mr_eat[["AUC"]][2],3))),
       col=c("#0000BB","#E41A1C"),
       lty=1, lwd=2,bty = "n")

#模型内部验证
library(survival)
library(rms)
library(pec)
library(riskRegression)
library(boot)

model1_iv <- Surv(time, MACE) ~ points_m1
model2_iv <- Surv(time, MACE) ~ points_m1+PrinRad1+PrinRad5+PrinRad14+PrinRad27
model3_iv <- Surv(time, MACE) ~ points_m2
model4_iv <- Surv(time, MACE) ~ points_m2+PrinRad1+PrinRad5+PrinRad14+PrinRad27

set.seed(123)
#内部验证clinical模型
cv_pec1 <- pec(
  list("Cox" = coxph(Surv(time, MACE) ~ points_m1, 
                     data = train_new, x = TRUE, y = TRUE)),
  formula = Surv(time, MACE) ~ points_m1,
  data = train_new,
  splitMethod = "cv10",  # 10折交叉验证
  B = 10,                # 重复次数
  times = seq(0, 60.6, by = 12),
  keepIndex = TRUE,
  keepModels = TRUE
)
print(cv_pec1)
cat("交叉验证IBS:", crps(cv_pec1)[1], "\n")

library(survival)
library(pec)
library(caret)
#clinical model
# 设置交叉验证
set.seed(123)
folds <- createFolds(train_new$MACE, k = 10)

# 存储每个fold的IBS
ibs_folds <- numeric(10)

for (fold in 1:10) {
  # 分割数据
  test_indices <- folds[[fold]]
  train_fold <- train_new[-test_indices, ]
  test_fold <- train_new[test_indices, ]
  
  # 训练模型
  cox_model <- coxph(Surv(time, MACE) ~ points_m1, 
                     data = train_fold, x = TRUE, y = TRUE)
  
  # 计算预测生存概率
  pred_surv <- predictSurvProb(cox_model, newdata = test_fold, 
                               times = seq(0, 60.6, by = 12))
  
  # 计算Brier分数
  brier_fold <- pec::pec(list(cox_model), 
                         formula = Surv(time, MACE) ~ 1,
                         data = test_fold,
                         times = seq(0, 60.6, by = 12),
                         start = 0,
                         exact = FALSE,
                         reference = FALSE,
                         verbose = FALSE)
  
  # 计算IBS
  ibs_folds[fold] <- crps(brier_fold)[1]
}

# 计算均值和95%置信区间
mean_ibs <- mean(ibs_folds)
sd_ibs <- sd(ibs_folds)
n_folds <- length(ibs_folds)

ci_lower <- mean_ibs - qt(0.975, df = n_folds-1) * sd_ibs/sqrt(n_folds)
ci_upper <- mean_ibs + qt(0.975, df = n_folds-1) * sd_ibs/sqrt(n_folds)

cat(sprintf("10折交叉验证IBS: %.4f (95%% CI: %.4f-%.4f)\n", 
            mean_ibs, ci_lower, ci_upper))

#内部验证MRI模型
cv_pec3 <- pec(
  list("Cox" = coxph(Surv(time, MACE) ~ points_m2, 
                     data = train_new, x = TRUE, y = TRUE)),
  formula = Surv(time, MACE) ~ points_m2,
  data = train_new,
  splitMethod = "cv10",  # 10折交叉验证
  B = 10,                # 重复次数
  times = seq(0, 60.6, by = 12),
  keepIndex = TRUE,
  keepModels = TRUE
)
print(cv_pec3)
cat("交叉验证IBS:", crps(cv_pec3)[1], "\n")

#MRI model
# 设置交叉验证
set.seed(123)
folds <- createFolds(train_new$MACE, k = 10)

# 存储每个fold的IBS
ibs_folds2 <- numeric(10)

for (fold in 1:10) {
  # 分割数据
  test_indices <- folds[[fold]]
  train_fold <- train_new[-test_indices, ]
  test_fold <- train_new[test_indices, ]
  
  # 训练模型
  cox_model2 <- coxph(Surv(time, MACE) ~ points_m2, 
                     data = train_fold, x = TRUE, y = TRUE)
  
  # 计算预测生存概率
  pred_surv2 <- predictSurvProb(cox_model2, newdata = test_fold, 
                               times = seq(0, 60.6, by = 12))
  
  # 计算Brier分数
  brier_fold2 <- pec::pec(list(cox_model2), 
                         formula = Surv(time, MACE) ~ 1,
                         data = test_fold,
                         times = seq(0, 60.6, by = 12),
                         start = 0,
                         exact = FALSE,
                         reference = FALSE,
                         verbose = FALSE)
  
  # 计算IBS
  ibs_folds2[fold] <- crps(brier_fold2)[1]
}

# 计算均值和95%置信区间
mean_ibs2 <- mean(ibs_folds2)
sd_ibs2 <- sd(ibs_folds2)
n_folds2 <- length(ibs_folds2)

ci_lower2 <- mean_ibs2 - qt(0.975, df = n_folds-1) * sd_ibs2/sqrt(n_folds2)
ci_upper2 <- mean_ibs2 + qt(0.975, df = n_folds-1) * sd_ibs2/sqrt(n_folds2)

cat(sprintf("10折交叉验证IBS: %.4f (95%% CI: %.4f-%.4f)\n", 
            mean_ibs2, ci_lower2, ci_upper2))

#Clinical+EAT model
# 设置交叉验证
set.seed(123)
folds <- createFolds(train_new$MACE, k = 10)

# 存储每个fold的IBS
ibs_folds3 <- numeric(10)

for (fold in 1:10) {
  # 分割数据
  test_indices <- folds[[fold]]
  train_fold <- train_new[-test_indices, ]
  test_fold <- train_new[test_indices, ]
  
  # 训练模型
  cox_model3 <- coxph(Surv(time, MACE) ~ points_m1+PrinRad1+PrinRad5+PrinRad14+PrinRad27, 
                      data = train_fold, x = TRUE, y = TRUE)
  
  # 计算预测生存概率
  pred_surv3 <- predictSurvProb(cox_model3, newdata = test_fold, 
                                times = seq(0, 60.6, by = 12))
  
  # 计算Brier分数
  brier_fold3 <- pec::pec(list(cox_model3), 
                          formula = Surv(time, MACE) ~ 1,
                          data = test_fold,
                          times = seq(0, 60.6, by = 12),
                          start = 0,
                          exact = FALSE,
                          reference = FALSE,
                          verbose = FALSE)
  
  # 计算IBS
  ibs_folds3[fold] <- crps(brier_fold3)[1]
}

# 计算均值和95%置信区间
mean_ibs3 <- mean(ibs_folds3)
sd_ibs3 <- sd(ibs_folds3)
n_folds3 <- length(ibs_folds3)

ci_lower3 <- mean_ibs3 - qt(0.975, df = n_folds-1) * sd_ibs3/sqrt(n_folds3)
ci_upper3 <- mean_ibs3 + qt(0.975, df = n_folds-1) * sd_ibs3/sqrt(n_folds3)

cat(sprintf("10折交叉验证IBS: %.4f (95%% CI: %.4f-%.4f)\n", 
            mean_ibs3, ci_lower3, ci_upper3))

#内部验证MRI+EAT模型
cv_pec4 <- pec(
  list("Cox" = coxph(Surv(time, MACE) ~ points_m2+PrinRad1+PrinRad5+PrinRad14+PrinRad27, 
                     data = train_new, x = TRUE, y = TRUE)),
  formula = Surv(time, MACE) ~ points_m2+PrinRad1+PrinRad5+PrinRad14+PrinRad27,
  data = train_new,
  splitMethod = "cv10",  # 10折交叉验证
  B = 10,                # 重复次数
  times = seq(0, 60.6, by = 12),
  keepIndex = TRUE,
  keepModels = TRUE
)
print(cv_pec4)
cat("交叉验证IBS:", crps(cv_pec4)[1], "\n")

#MRI+EAT model
# 设置交叉验证
set.seed(123)
folds <- createFolds(train_new$MACE, k = 10)

# 存储每个fold的IBS
ibs_folds4 <- numeric(10)

for (fold in 1:10) {
  # 分割数据
  test_indices <- folds[[fold]]
  train_fold <- train_new[-test_indices, ]
  test_fold <- train_new[test_indices, ]
  
  # 训练模型
  cox_model4 <- coxph(Surv(time, MACE) ~ points_m2+PrinRad1+PrinRad5+PrinRad14+PrinRad27, 
                      data = train_fold, x = TRUE, y = TRUE)
  
  # 计算预测生存概率
  pred_surv4 <- predictSurvProb(cox_model4, newdata = test_fold, 
                                times = seq(0, 60.6, by = 12))
  
  # 计算Brier分数
  brier_fold4 <- pec::pec(list(cox_model4), 
                          formula = Surv(time, MACE) ~ 1,
                          data = test_fold,
                          times = seq(0, 60.6, by = 12),
                          start = 0,
                          exact = FALSE,
                          reference = FALSE,
                          verbose = FALSE)
  
  # 计算IBS
  ibs_folds4[fold] <- crps(brier_fold4)[1]
}

# 计算均值和95%置信区间
mean_ibs4 <- mean(ibs_folds4)
sd_ibs4 <- sd(ibs_folds4)
n_folds4 <- length(ibs_folds4)

ci_lower4 <- mean_ibs4 - qt(0.975, df = n_folds-1) * sd_ibs4/sqrt(n_folds4)
ci_upper4 <- mean_ibs4 + qt(0.975, df = n_folds-1) * sd_ibs4/sqrt(n_folds4)

cat(sprintf("10折交叉验证IBS: %.4f (95%% CI: %.4f-%.4f)\n", 
            mean_ibs4, ci_lower4, ci_upper4))

# 计算C指数和Brier评分的函数
calculate_metrics <- function(data, indices, formula) {
  # 训练集和测试集
  train_data <- data[indices, ]
  test_data <- data[-indices, ]
  
  # 拟合Cox模型
  cox_model <- coxph(formula, data = train_data, x=TRUE)
  
  # 计算C指数
  c_index <- summary(cox_model)$concordance[1]
  
  # 设置预测时间点（例如中位生存时间）
  pred_times <- median(train_data$time)
  
  # 计算Brier评分
  brier_score <- tryCatch({
    pred <- predictSurvProb(cox_model, newdata = test_data, times = pred_times)
    mean((pred - as.numeric(test_data$time > pred_times))^2, na.rm = TRUE)
  }, error = function(e) NA)
  
  return(c(c_index = c_index, brier_score = brier_score))
}

perform_10fold_cv <- function(data, formula, nfolds = 10) {
  set.seed(123)
  
  # 创建折ID
  folds <- cut(seq(1, nrow(data)), breaks = nfolds, labels = FALSE)
  
  results <- data.frame(
    fold = 1:nfolds,
    c_index = numeric(nfolds),
    brier_score = numeric(nfolds)
  )
  
  for(i in 1:nfolds) {
    # 分割数据
    test_indices <- which(folds == i, arr.ind = TRUE)
    train_data <- data[-test_indices, ]
    test_data <- data[test_indices, ]
    
    # 拟合模型
    cox_model <- coxph(formula, data = train_data, x= TRUE)
    
    # 计算C指数
    c_index <- summary(cox_model)$concordance[1]
    
    # 计算Brier评分
    pred_times <- median(train_data$time)
    pred_prob <- predictSurvProb(cox_model, newdata = test_data, times = pred_times)
    brier_score <- mean((pred_prob - as.numeric(test_data$time > pred_times))^2, na.rm = TRUE)
    
    results$c_index[i] <- c_index
    results$brier_score[i] <- brier_score
  }
  
  return(results)
}

# 定义不同的模型公式
formula1 <- Surv(time, MACE) ~ points_m1
formula2 <- Surv(time, MACE) ~ points_m2
formula3 <- Surv(time, MACE) ~ points_m1+PrinRad1+PrinRad5+PrinRad14+PrinRad27
formula4 <- Surv(time, MACE) ~ points_m2+PrinRad1+PrinRad5+PrinRad14+PrinRad27

models <- list(
  "Model1" = formula1,
  "Model2" = formula2, 
  "Model3" = formula3,
  "Model4" = formula4
)

# 对每个模型进行10折交叉验证
model_results <- list()

for(model_name in names(models)) {
  cat("正在评估模型:", model_name, "\n")
  results <- perform_10fold_cv(train_new, models[[model_name]])
  model_results[[model_name]] <- results
}

# 汇总结果
summary_results <- data.frame()
for(model_name in names(model_results)) {
  results <- model_results[[model_name]]
  summary_results <- rbind(summary_results, data.frame(
    Model = model_name,
    Mean_C_index = mean(results$c_index),
    SD_C_index = sd(results$c_index),
    Mean_Brier = mean(results$brier_score),
    SD_Brier = sd(results$brier_score),
    Brier = results$brier_score
  ))
}

print(summary_results)

# 比较不同模型的C指数
compare_models <- function(model_results) {
  n_models <- length(model_results)
  model_names <- names(model_results)
  
  # 创建比较矩阵
  comparison_matrix <- matrix(NA, nrow = n_models, ncol = n_models)
  rownames(comparison_matrix) <- model_names
  colnames(comparison_matrix) <- model_names
  
  # 进行配对t检验
  for(i in 1:(n_models-1)) {
    for(j in (i+1):n_models) {
      t_test <- t.test(model_results[[i]]$c_index, 
                       model_results[[j]]$c_index, 
                       paired = TRUE)
      comparison_matrix[i, j] <- t_test$p.value
      comparison_matrix[j, i] <- t_test$p.value
    }
  }
  
  return(comparison_matrix)
}

# 执行比较
p_value_matrix <- compare_models(model_results)
print("模型C指数比较的p值矩阵:")
print(p_value_matrix)

#分半小提琴图
install.packages("gghalves")
library(gghalves)
library(ggplot2)
library(tidyverse)

#按clinical risk分组，MACE与非MACE的PrinRad1差异
train_new$risk_m1 <- as.factor(train_new$risk_m1)
train_new$MACE <- as.factor(train_new$MACE)
ggplot()+
  geom_half_violin(
    data = train_new %>% filter(MACE == 0),
    aes(x = risk_m1, y = PrinRad1),colour = "white",fill="#99CC66",side = "l"
  )+
  geom_half_violin(
    data = train_new %>% filter(MACE == 1),
    aes(x = risk_m1, y = PrinRad1),colour = "white",fill = "#FF4500",side = "r"
  )+
  xlab("")+
  ylab("")+
  geom_line() +
  scale_y_continuous(
    breaks = seq(-60, 60, by = 20),        # 刻度位置
    labels = seq(-60, 60, by = 20)         # 刻度标签
  ) +
  scale_x_discrete(
    labels = c("0" = "Low Clinical Risk", "1" = "High Clinical Risk")
  ) +
  theme(
    axis.line = element_line(color = "black", size = 0.5),
    axis.ticks = element_line(color = "black", size = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    axis.text.x = element_text(
      size = 15,           # 字体大小
      face = "bold",       # 字体粗细
      color = "black",     # 字体颜色
    ),
    axis.text.y = element_text(
      size = 15,
      face = "plain",      # 正常粗细
      color = "black"
    ),
  )+
  geom_point(data = train_new, 
             aes(x = risk_m1,y = PrinRad1, fill = MACE),
             stat = 'summary', fun = mean,
             position = position_dodge(width = 0.2))+
  stat_summary(data = train_new, aes(x=risk_m1,y=PrinRad1,fill = MACE,colour = MACE),
               fun.min = function(x){quantile(x)[2]},
               fun.max = function(x){quantile(x)[4]},
               geom = 'errorbar', color='black',
               width = 0.01, size = 0.5,
               position = position_dodge(width = 0.2))+
  theme(legend.position = "none")
#按MRI risk分组，MACE与非MACE的PrinRad1差异
train_new$risk_m2 <- as.factor(train_new$risk_m2)
train_new$MACE <- as.factor(train_new$MACE)
ggplot()+
  geom_half_violin(
    data = train_new %>% filter(MACE == 0),
    aes(x = risk_m2, y = PrinRad1),colour = "white",fill="#99CC66",side = "l"
  )+
  geom_half_violin(
    data = train_new %>% filter(MACE == 1),
    aes(x = risk_m2, y = PrinRad1),colour = "white",fill = "#FF4500",side = "r"
  )+
  xlab("")+
  ylab("")+
  geom_line() +
  scale_y_continuous(
    breaks = seq(-60, 60, by = 20),        # 刻度位置
    labels = seq(-60, 60, by = 20)         # 刻度标签
  ) +
  scale_x_discrete(
    labels = c("0" = "Low MRI Risk", "1" = "High MRI Risk")
  ) +
  theme(
    axis.line = element_line(color = "black", size = 0.5),
    axis.ticks = element_line(color = "black", size = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    axis.text.x = element_text(
      size = 15,           # 字体大小
      face = "bold",       # 字体粗细
      color = "black",     # 字体颜色
    ),
    axis.text.y = element_text(
      size = 15,
      face = "plain",      # 正常粗细
      color = "black"
    ),
  )+
  geom_point(data = train_new, 
             aes(x = risk_m2,y = PrinRad1, fill = MACE),
             stat = 'summary', fun = mean,
             position = position_dodge(width = 0.2))+
  stat_summary(data = train_new, aes(x=risk_m2,y=PrinRad1,fill = MACE,colour = MACE),
               fun.min = function(x){quantile(x)[2]},
               fun.max = function(x){quantile(x)[4]},
               geom = 'errorbar', color='black',
               width = 0.01, size = 0.5,
               position = position_dodge(width = 0.2))+
  theme(legend.position = "none")

#按clinical risk分组，MACE与非MACE的PrinRad5差异
train_new$risk_m1 <- as.factor(train_new$risk_m1)
train_new$MACE <- as.factor(train_new$MACE)
ggplot()+
  geom_half_violin(
    data = train_new %>% filter(MACE == 0),
    aes(x = risk_m1, y = PrinRad5),colour = "white",fill="#99CC66",side = "l"
  )+
  geom_half_violin(
    data = train_new %>% filter(MACE == 1),
    aes(x = risk_m1, y = PrinRad5),colour = "white",fill = "#FF4500",side = "r"
  )+
  xlab("")+
  ylab("")+
  geom_line() +
  scale_y_continuous(
    breaks = seq(-20, 20, by = 10),        # 刻度位置
    labels = seq(-20, 20, by = 10) # 刻度标签
  ) +
  coord_cartesian(ylim = c(-20, 20))+
  scale_x_discrete(
    labels = c("0" = "Low Clinical Risk", "1" = "High Clinical Risk")
  ) +
  theme(
    axis.line = element_line(color = "black", size = 0.5),
    axis.ticks = element_line(color = "black", size = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    axis.text.x = element_text(
      size = 15,           # 字体大小
      face = "bold",       # 字体粗细
      color = "black",     # 字体颜色
    ),
    axis.text.y = element_text(
      size = 15,
      face = "plain",      # 正常粗细
      color = "black"
    ),
  )+
  geom_point(data = train_new, 
             aes(x = risk_m1,y = PrinRad5, fill = MACE),
             stat = 'summary', fun = mean,
             position = position_dodge(width = 0.2))+
  stat_summary(data = train_new, aes(x=risk_m1,y=PrinRad5,fill = MACE,colour = MACE),
               fun.min = function(x){quantile(x)[2]},
               fun.max = function(x){quantile(x)[4]},
               geom = 'errorbar', color='black',
               width = 0.01, size = 0.5,
               position = position_dodge(width = 0.2))+
  theme(legend.position = "none")
#按MRI risk分组，MACE与非MACE的PrinRad5差异
train_new$risk_m2 <- as.factor(train_new$risk_m2)
train_new$MACE <- as.factor(train_new$MACE)
ggplot()+
  geom_half_violin(
    data = train_new %>% filter(MACE == 0),
    aes(x = risk_m2, y = PrinRad5),colour = "white",fill="#99CC66",side = "l"
  )+
  geom_half_violin(
    data = train_new %>% filter(MACE == 1),
    aes(x = risk_m2, y = PrinRad5),colour = "white",fill = "#FF4500",side = "r"
  )+
  xlab("")+
  ylab("")+
  geom_line() +
  scale_y_continuous(
    breaks = seq(-20, 20, by = 10),        # 刻度位置
    labels = seq(-20, 20, by = 10) # 刻度标签
  ) +
  coord_cartesian(ylim = c(-20, 20))+
  scale_x_discrete(
    labels = c("0" = "Low MRI Risk", "1" = "High MRI Risk")
  ) +
  theme(
    axis.line = element_line(color = "black", size = 0.5),
    axis.ticks = element_line(color = "black", size = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    axis.text.x = element_text(
      size = 15,           # 字体大小
      face = "bold",       # 字体粗细
      color = "black",     # 字体颜色
    ),
    axis.text.y = element_text(
      size = 15,
      face = "plain",      # 正常粗细
      color = "black"
    ),
  )+
  geom_point(data = train_new, 
             aes(x = risk_m2,y = PrinRad5, fill = MACE),
             stat = 'summary', fun = mean,
             position = position_dodge(width = 0.2))+
  stat_summary(data = train_new, aes(x=risk_m2, y=PrinRad5, fill = MACE, colour = MACE),
               fun.min = function(x){quantile(x)[2]},
               fun.max = function(x){quantile(x)[4]},
               geom = 'errorbar', color='black',
               width = 0.01, size = 0.5,
               position = position_dodge(width = 0.2))+
  theme(legend.position = "none")

#按clinical risk分组，MACE与非MACE的PrinRad14差异
ggplot()+
  geom_half_violin(
    data = train_new %>% filter(MACE == 0),
    aes(x = risk_m1, y = PrinRad14),colour = "white",fill="#99CC66",side = "l"
  )+
  geom_half_violin(
    data = train_new %>% filter(MACE == 1),
    aes(x = risk_m1, y = PrinRad14),colour = "white",fill = "#FF4500",side = "r"
  )+
  xlab("")+
  ylab("")+
  geom_line() +
  scale_y_continuous(
    breaks = seq(-8, 8, by = 4),        # 刻度位置
    labels = seq(-8, 8, by = 4) # 刻度标签
  ) +
  coord_cartesian(ylim = c(-8, 8))+
  scale_x_discrete(
    labels = c("0" = "Low Clinical Risk", "1" = "High Clinical Risk")
  ) +
  theme(
    axis.line = element_line(color = "black", size = 0.5),
    axis.ticks = element_line(color = "black", size = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    axis.text.x = element_text(
      size = 15,           # 字体大小
      face = "bold",       # 字体粗细
      color = "black",     # 字体颜色
    ),
    axis.text.y = element_text(
      size = 15,
      face = "plain",      # 正常粗细
      color = "black"
    ),
  )+
  geom_point(data = train_new, 
             aes(x = risk_m1,y = PrinRad14, fill = MACE),
             stat = 'summary', fun = mean,
             position = position_dodge(width = 0.2))+
  stat_summary(data = train_new, aes(x=risk_m1, y=PrinRad14, fill = MACE, colour = MACE),
               fun.min = function(x){quantile(x)[2]},
               fun.max = function(x){quantile(x)[4]},
               geom = 'errorbar', color='black',
               width = 0.01, size = 0.5,
               position = position_dodge(width = 0.2))+
  theme(legend.position = "none")
#按MRI risk分组，MACE与非MACE的PrinRad14差异
ggplot()+
  geom_half_violin(
    data = train_new %>% filter(MACE == 0),
    aes(x = risk_m2, y = PrinRad14),colour = "white",fill="#99CC66",side = "l"
  )+
  geom_half_violin(
    data = train_new %>% filter(MACE == 1),
    aes(x = risk_m2, y = PrinRad14),colour = "white",fill = "#FF4500",side = "r"
  )+
  xlab("")+
  ylab("")+
  geom_line() +
  scale_y_continuous(
    breaks = seq(-8, 8, by = 4),        # 刻度位置
    labels = seq(-8, 8, by = 4) # 刻度标签
  ) +
  coord_cartesian(ylim = c(-8, 8))+
  scale_x_discrete(
    labels = c("0" = "Low MRI Risk", "1" = "High MRI Risk")
  ) +
  theme(
    axis.line = element_line(color = "black", size = 0.5),
    axis.ticks = element_line(color = "black", size = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    axis.text.x = element_text(
      size = 15,           # 字体大小
      face = "bold",       # 字体粗细
      color = "black",     # 字体颜色
    ),
    axis.text.y = element_text(
      size = 15,
      face = "plain",      # 正常粗细
      color = "black"
    ),
  )+
  geom_point(data = train_new, 
             aes(x = risk_m2,y = PrinRad14, fill = MACE),
             stat = 'summary', fun = mean,
             position = position_dodge(width = 0.2))+
  stat_summary(data = train_new, aes(x=risk_m2, y=PrinRad14, fill = MACE, colour = MACE),
               fun.min = function(x){quantile(x)[2]},
               fun.max = function(x){quantile(x)[4]},
               geom = 'errorbar', color='black',
               width = 0.01, size = 0.5,
               position = position_dodge(width = 0.2))+
  theme(legend.position = "none")

#按clinical risk分组，MACE与非MACE的PrinRad27差异
ggplot()+
  geom_half_violin(
    data = train_new %>% filter(MACE == 0),
    aes(x = risk_m1, y = PrinRad27),colour = "white",fill="#99CC66",side = "l"
  )+
  geom_half_violin(
    data = train_new %>% filter(MACE == 1),
    aes(x = risk_m1, y = PrinRad27),colour = "white",fill = "#FF4500",side = "r"
  )+
  xlab("")+
  ylab("")+
  geom_line() +
  scale_y_continuous(
    breaks = seq(-5, 5, by = 2),        # 刻度位置
    labels = seq(-5, 5, by = 2) # 刻度标签
  ) +
  coord_cartesian(ylim = c(-5, 5))+
  scale_x_discrete(
    labels = c("0" = "Low Clinical Risk", "1" = "High Clinical Risk")
  ) +
  theme(
    axis.line = element_line(color = "black", size = 0.5),
    axis.ticks = element_line(color = "black", size = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    axis.text.x = element_text(
      size = 15,           # 字体大小
      face = "bold",       # 字体粗细
      color = "black",     # 字体颜色
    ),
    axis.text.y = element_text(
      size = 15,
      face = "plain",      # 正常粗细
      color = "black"
    ),
  )+
  geom_point(data = train_new, 
             aes(x = risk_m1,y = PrinRad27, fill = MACE),
             stat = 'summary', fun = mean,
             position = position_dodge(width = 0.2))+
  stat_summary(data = train_new, aes(x=risk_m1, y=PrinRad27, fill = MACE, colour = MACE),
               fun.min = function(x){quantile(x)[2]},
               fun.max = function(x){quantile(x)[4]},
               geom = 'errorbar', color='black',
               width = 0.01, size = 0.5,
               position = position_dodge(width = 0.2))+
  theme(legend.position = "none")
#MRI Risk分组，MACE与非MACE的PrinRad27差异
ggplot()+
  geom_half_violin(
    data = train_new %>% filter(MACE == 0),
    aes(x = risk_m2, y = PrinRad27),colour = "white",fill="#99CC66",side = "l"
  )+
  geom_half_violin(
    data = train_new %>% filter(MACE == 1),
    aes(x = risk_m2, y = PrinRad27),colour = "white",fill = "#FF4500",side = "r"
  )+
  xlab("")+
  ylab("")+
  geom_line() +
  scale_y_continuous(
    breaks = seq(-5, 5, by = 2),        # 刻度位置
    labels = seq(-5, 5, by = 2) # 刻度标签
  ) +
  coord_cartesian(ylim = c(-5, 5))+
  scale_x_discrete(
    labels = c("0" = "Low MRI Risk", "1" = "High MRI Risk")
  ) +
  theme(
    axis.line = element_line(color = "black", size = 0.5),
    axis.ticks = element_line(color = "black", size = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    axis.text.x = element_text(
      size = 15,           # 字体大小
      face = "bold",       # 字体粗细
      color = "black",     # 字体颜色
    ),
    axis.text.y = element_text(
      size = 15,
      face = "plain",      # 正常粗细
      color = "black"
    ),
  )+
  geom_point(data = train_new, 
             aes(x = risk_m2,y = PrinRad27, fill = MACE),
             stat = 'summary', fun = mean,
             position = position_dodge(width = 0.2))+
  stat_summary(data = train_new, aes(x=risk_m2, y=PrinRad27, fill = MACE, colour = MACE),
               fun.min = function(x){quantile(x)[2]},
               fun.max = function(x){quantile(x)[4]},
               geom = 'errorbar', color='black',
               width = 0.01, size = 0.5,
               position = position_dodge(width = 0.2))+
  theme(legend.position = "none")

#外部验证
#对test cohort进行多重插补
library(mice)
vars_to_impute_test <- c("age", "BMI", "BNP", "HbA1c", "ALB", "EDVI", "ESVI", 
                         "LVEF", "LVMI", "GlobalT1", "T2_mean", "T2star")
imp_test <- mice(ex_test[, vars_to_impute_test], 
                 m = 5, 
                 seed = 1234,
                 printFlag = FALSE)
test_imp = complete(imp_test,action = 1)
View(test_imp)
ex_test$age_imp <- test_imp$age
ex_test$BMI_imp <- test_imp$BMI
ex_test$BNP_imp <- test_imp$BNP/100
ex_test$HbA1c_imp <- test_imp$HbA1c
ex_test$ALB_imp <- test_imp$ALB
ex_test$EDVI_imp <- test_imp$EDVI
ex_test$ESVI_imp <- test_imp$ESVI
ex_test$LVEF_imp <- test_imp$LVEF
ex_test$LVMI_imp <- test_imp$LVMI
ex_test$GlobalT1_imp <- test_imp$GlobalT1
ex_test$T2_imp <- test_imp$T2_mean
ex_test$T2star_imp <- test_imp$T2star

#训练队列和验证队列基线比较
#把两个插补过的队列合并为一个数据集
library(writexl)
write_xlsx(train_new,"~/Desktop/train.xlsx")
write_xlsx(ex_test,"~/Desktop/test.xlsx")
#baseline table
library(foreign)
library(tableone)
all_data$TG_imp <- as.numeric(all_data$TG_imp)
#将所有变量定义为allVars
allVars_tt <- c("gender", "age_imp", "BMI_imp","dialysis_time_imp", "HTN", "DM", 
                "BNP_imp", "Hb_imp", "HbA1c_imp", "ALB_imp", "TC_imp", "TG_imp", 
                "Ca", "P", "PTH")
#将分类变量定义为fVars
fVars_tt <- c("gender","HTN", "DM")
#非正态变量
bb_tt <- c("dialysis_time_imp","BNP_imp","PTH")
tab1_tt <- CreateTableOne(vars = allVars_tt,strata = "group",data = all_data,
                          factorVars = fVars_tt,addOverall = F)
tab1_tt <- print(tab1_tt, nonnormal=bb_tt, exact = fVars_tt, quote = FALSE,
                 noSpaces = T, printToggle = F, showAllLevels = T)
print(tab1_tt)

#把用于构建模型的指标提取出来
library(nomogramFormula)
library(survival)
library(rms)
library(dplyr)

dd_test <- datadist(ex_test)
options(datadist = "dd")

data_test <- data.frame(no=c(1:50))
data_test$LVEF_imp <- ex_test$LVEF_imp
data_test$LVMI_imp <- ex_test$LVMI_imp
data_test$GlobalT1_imp <- ex_test$GlobalT1_imp
data_test$T2_imp <- ex_test$T2_imp
data_test$T2star_imp <- ex_test$T2star_imp

data_test$age_imp <- ex_test$age_imp
data_test$BNP_per100_imp <- ex_test$BNP_imp
data_test$HbA1c_imp <- ex_test$HbA1c_imp
data_test$ALB_imp <- ex_test$ALB_imp

data_test <- select(data_test,-1)
data_test$MACE <- ex_test$MACE
data_test$time <- ex_test$time
data_test$PrinRad1 <- ex_test$PrinRad1
data_test$PrinRad5 <- ex_test$PrinRad5
data_test$PrinRad14 <- ex_test$PrinRad14
data_test$PrinRad27 <- ex_test$PrinRad27

test.P1 <- coxph(Surv(time, MACE)~PrinRad1, data = data_test)
summary(test.P1) # P = 0.005
test.P5 <- coxph(Surv(time, MACE)~PrinRad5, data = data_test)
summary(test.P5) # P = 0.248
test.P14 <- coxph(Surv(time, MACE)~PrinRad14, data = data_test)
summary(test.P14) # P = 0.21
test.P27 <- coxph(Surv(time, MACE)~PrinRad27, data = data_test)
summary(test.P27) # P = 0.368

#用训练队列中构建的模型计算外部验证队列中受试者的临床和MRI危险评分，并分组
results_test_cli <- formula_rd(nomogram = nom_m1)
data_test$points_cli <- points_cal(formula = results_test_cli$formula, rd = data_test)[[1]]

results_test_mri <- formula_rd(nomogram = nom_m2)
data_test$points_mri <- points_cal(formula = results_test_mri$formula, rd = data_test)[[1]]

data_test$risk_cli <- NA
#clinical risk score: median=112.86 cutoff=120.8619
data_test$risk_cli[data_test$points_cli < 120.86] <- 0
data_test$risk_cli[data_test$points_cli >= 120.86] <- 1

data_test$risk_mri <- NA
#mri risk score: median=117.5418 cutoff=118.5811
data_test$risk_mri[data_test$points_mri < 118.5811] <- 0
data_test$risk_mri[data_test$points_mri >= 118.5811] <- 1

#验证队列临床模型
test_cli <- coxph(Surv(time,MACE)~points_cli, data = data_test)
summary(test_cli)
#验证队列临床+EAT模型
test_cli_eat <- coxph(Surv(time,MACE)~points_cli+PrinRad1+PrinRad5+PrinRad14+PrinRad27, data = data_test)
summary(test_cli_eat)
#模型比较
anova(test_cli, test_cli_eat)
#验证队列MRI模型
test_mr <- coxph(Surv(time,MACE)~points_mri, data = data_test)
summary(test_mr)
#验证队列MRI+EAT模型
test_mr_eat <- coxph(Surv(time,MACE)~points_mri+PrinRad1+PrinRad5+PrinRad14+PrinRad27, data = data_test)
summary(test_mr_eat)
#模型比较
anova(test_mr, test_mr_eat)
test_eat <- coxph(Surv(time, MACE)~PrinRad1+PrinRad5+PrinRad14+PrinRad27, data = data_test)
summary(test_eat)

# 假设您的训练模型已保存为 model_mri_train
# 外部验证数据为 data_test

# 1. 使用训练好的模型预测外部队列的风险
pred_risk_test <- 1 - survest(model_mri_train, 
                              newdata = data_test, 
                              times = 30)$surv

# 2. 将外部队列患者按预测风险分组（如10组）
risk_groups <- cut(pred_risk_test, 
                   breaks = quantile(pred_risk_test, probs = seq(0, 1, 0.25), na.rm = TRUE),
                   include.lowest = TRUE)

# 3. 计算每组的平均预测风险
group_means <- tapply(pred_risk_test, risk_groups, mean, na.rm = TRUE)

# 4. 计算每组的观测风险（KM估计器）
# 首先为每个患者标记在30个月内是否发生事件
data_test$event_by_30 <- with(data_test, ifelse(time <= 30 & MACE == 1, 1, 0))

# 按组计算观测事件率
group_obs <- tapply(data_test$event_by_30, risk_groups, mean, na.rm = TRUE)

# 5. 创建校准数据框
cal_data <- data.frame(
  pred_risk = as.numeric(group_means),
  obs_risk = as.numeric(group_obs),
  group = names(group_means)
)

# 6. 绘制校准曲线
plot(cal_data$pred_risk, cal_data$obs_risk,
     xlim = c(0, max(cal_data$pred_risk, 0.5)), 
     ylim = c(0, max(cal_data$obs_risk, 0.5)),
     xlab = "Predicted Event Risk at 30 Months",
     ylab = "Observed Event Rate at 30 Months",
     main = "Calibration Curve: MRI Model (External Validation Cohort)",
     pch = 19, col = "blue", cex = 1.5)
abline(0, 1, col = "red", lty = 2, lwd = 2)  # 理想对角线
grid()

# 添加平滑线（可选）
if (nrow(cal_data) >= 3) {
  lines(lowess(cal_data$pred_risk, cal_data$obs_risk, f = 2/3), 
        col = "darkgreen", lwd = 2)
  legend("topleft", 
         legend = c("Risk Groups", "Ideal", "Lowess Smooth"),
         col = c("blue", "red", "darkgreen"), 
         pch = c(19, NA, NA), lty = c(NA, 2, 1), lwd = c(NA, 2, 2))
} else {
  legend("topleft", 
         legend = c("Risk Groups", "Ideal"),
         col = c("blue", "red"), 
         pch = c(19, NA), lty = c(NA, 2), lwd = c(NA, 2))
}

# 7. 添加组样本量标签（重要！）
group_counts <- table(risk_groups)
text(cal_data$pred_risk, cal_data$obs_risk, 
     labels = paste0("n=", group_counts), 
     pos = 3, cex = 0.8, col = "darkgray")

mri_test <- cph(Surv(time, MACE)~points_mri,
                     data = data_test,
                     time.inc = 30,
                     surv = TRUE,
                     x = T, y = T)
cal_mri_test <- calibrate(mri_test,
                          u=30,B=500,
                          m=12,
                          cmethod = "KM")
plot(cal_mri_test, riskdist = F, subtitles = F)

# 使用上面创建的 cal_data 数据框

# 1. 拟合线性回归（使用组平均数据）
if (nrow(cal_data) >= 3) {
  lm_fit <- lm(obs_risk ~ pred_risk, data = cal_data)
  cal_slope <- coef(lm_fit)[2]
  cal_intercept <- coef(lm_fit)[1]
  rsquared <- summary(lm_fit)$r.squared
  
  # 在图上添加回归线
  abline(lm_fit, col = "orange", lwd = 2, lty = 3)
  
  # 2. 输出结果
  cat("=== External Validation Calibration Metrics ===\n")
  cat("Calibration Slope:", round(cal_slope, 3), "(理想值=1)\n")
  cat("Calibration Intercept:", round(cal_intercept, 3), "(理想值=0)\n")
  cat("R-squared:", round(rsquared, 3), "\n")
  cat("Number of risk groups:", nrow(cal_data), "\n")
  cat("Total patients in validation:", nrow(data_test), "\n")
  
  # 3. 计算Hosmer-Lemeshow检验
  hl_stat <- sum(((cal_data$obs_risk - cal_data$pred_risk)^2 * group_counts) / 
                   (cal_data$pred_risk * (1 - cal_data$pred_risk) + 0.001))
  hl_p <- 1 - pchisq(hl_stat, df = nrow(cal_data) - 2)
  cat("\nHosmer-Lemeshow Test (approximate):\n")
  cat("  Chi-square =", round(hl_stat, 2), 
      ", df =", nrow(cal_data) - 2, 
      ", p =", round(hl_p, 3), "\n")
  
} else {
  cat("Warning: Too few risk groups (", nrow(cal_data), ") for calibration metrics.\n")
}

#calibration curve斜率和截距
val_mri_test <- validate(mri_test,
                         method = "boot",
                         B = 200,        # Bootstrap次数，建议200-500
                         dxy = TRUE,     # 计算Dxy (与C-index相关)
                         pr = FALSE,     # 不计算比例风险假设检验
                         u = 30)  
corrected_slope_index6 <- which(rownames(val_mri_test) == "Slope" | rownames(val_mri_test) == "Corrected Slope")
if(length(corrected_slope_index6) > 0) {
  corrected_slope6 <- val_mri_test[corrected_slope_index6, "index.corrected"]
  cat("Corrected Calibration Slope (Bootstrap):", round(corrected_slope6, 3), "\n")
  cat("Interpretation: A slope of", round(corrected_slope6, 3), 
      "indicates", ifelse(corrected_slope6 < 1, "some overfitting (predictions may need shrinkage).", 
                          "good calibration (close to 1)."), "\n")
} else {
  cat("Slope not found in validation output. Trying alternative method...\n")
}
# 2. 计算在时间点30的预测风险（使用 survest）
pred_survival6 <- survest(mri_test, newdata = data_test, times = 30)$surv
pred_risk6 <- 1 - pred_survival6
mean_pred_risk6 <- mean(pred_risk6, na.rm = TRUE)

# 3. 计算在时间点30的观测风险（KM估计）
km_fit_test <- survfit(Surv(time, MACE) ~ 1, data = data_test)
km_summary_test <- summary(km_fit_test, times = 24)

# 检查是否有在时间点30的KM估计
if (length(km_summary_test$surv) == 0) {
  # 如果没有精确在30的估计，使用最接近的时间点
  # 或者使用以下方法插值
  cat("Warning: No KM estimate exactly at time 30. Using available estimates.\n")
  # 方法：获取所有时间点的KM估计
  km_times_test <- km_fit_test$time
  km_surv_test <- km_fit_test$surv
  # 找到最接近30的时间点
  closest_time_test <- km_times_test[which.min(abs(km_times_test - 30))]
  closest_idx_test <- which(km_times_test == closest_time_test)
  observed_risk_test <- 1 - km_surv_test[closest_idx_test]
  cat("Using KM estimate at time", closest_time_test, "months\n")
} else {
  observed_risk_test <- 1 - km_summary_test$surv
}

# 4. 计算校准截距
cal_intercept6 <- observed_risk_test - (corrected_slope6 * mean_pred_risk6)

# 5. 输出结果
cat("\n=== Calibration Metrics at 24 Months ===\n")
cat("Mean predicted risk:", round(mean_pred_risk6, 3), "\n")
cat("Observed risk (KM):", round(observed_risk_test, 3), "\n")
cat("Corrected calibration slope (β):", round(corrected_slope6, 3), "\n")
cat("Calibration intercept (α):", round(cal_intercept6, 3), "\n")


#验证队列中的MRI+EAT模型
mri_EAT_test <- cph(Surv(time, MACE)~points_mri + PrinRad1 + PrinRad5 + PrinRad14 + PrinRad27,
                    data = data_test,
                    time.inc = 24,
                    surv = TRUE,
                    x = T, y = T)

#计算积分Brier分数
library(pec)
models_test <- list(
  "Null" = coxph(Surv(time, MACE) ~ 1, data = data_test, x = TRUE, y = TRUE),
  "Cox_cli" = coxph(Surv(time, MACE) ~ points_cli, data = data_test, x = TRUE, y = TRUE),
  "Cox_mri" = coxph(Surv(time, MACE) ~ points_mri, data = data_test, x = TRUE, y = TRUE),
  "Cox_cli_EAT" = coxph(Surv(time, MACE)~points_cli+PrinRad1+PrinRad5+PrinRad14+PrinRad27, data = data_test, x = TRUE, y = TRUE),
  "Cox_mri_EAT" = coxph(Surv(time, MACE)~points_mri+PrinRad1+PrinRad5+PrinRad14+PrinRad27, data = data_test, x = TRUE, y = TRUE)
)
pec_results_test <- pec(models_test, formula = Surv(time, MACE) ~ 1, data = data_test)
ibs_scores_test <- crps(pec_results_test)

print("积分Brier分数比较:")
print(ibs_scores_test)

#计算IBS的95%置信区间
library(survival)
library(pec)
library(boot)

set.seed(123)  # 设置随机种子保证结果可重复
B <- 1000  # bootstrap次数，根据计算资源可以调整

# 定义计算IBS的函数
calc_ibs_boot <- function(data, indices) {
  # 1. 创建bootstrap样本
  boot_data <- data[indices, ]
  
  # 2. 在bootstrap样本上拟合模型
  models_test <- list(
    "Null" = coxph(Surv(time, MACE) ~ 1, data = boot_data, x = TRUE, y = TRUE),
    "Cox_cli" = coxph(Surv(time, MACE) ~ points_cli, data = boot_data, x = TRUE, y = TRUE),
    "Cox_mri" = coxph(Surv(time, MACE) ~ points_mri, data = boot_data, x = TRUE, y = TRUE),
    "Cox_cli_EAT" = coxph(Surv(time, MACE)~points_cli+PrinRad1+PrinRad5+PrinRad14+PrinRad27, 
                          data = boot_data, x = TRUE, y = TRUE),
    "Cox_mri_EAT" = coxph(Surv(time, MACE)~points_mri+PrinRad1+PrinRad5+PrinRad14+PrinRad27, 
                          data = boot_data, x = TRUE, y = TRUE)
  )
  
  # 3. 计算PEC和IBS
  pec_boot_test <- tryCatch({
    pec(models_test, formula = Surv(time, MACE) ~ 1, data = boot_data)
  }, error = function(e) {
    return(NULL)
  })
  
  if(is.null(pec_boot_test)) return(rep(NA, length(models_test)))
  
  # 4. 提取IBS值
  ibs_boot_test <- crps(pec_boot_test)
  
  # 根据你的输出结构提取IBS值
  # 注意：需要根据实际的列名调整
  if("IBS" %in% colnames(ibs_boot_test)) {
    return(as.numeric(ibs_boot_test[, "IBS"]))
  } else if("Brier" %in% colnames(ibs_boot_test)) {
    return(as.numeric(ibs_boot_test[, "Brier"]))
  } else {
    return(as.numeric(ibs_boot_test[, 1]))  # 默认取第一列
  }
}

# 执行bootstrap
boot_results_test <- boot::boot(
  data = data_test,
  statistic = calc_ibs_boot,
  R = B,
  parallel = "multicore",  # 如果支持并行，可以加速计算
  ncpus = parallel::detectCores() - 1
)

# 输出结果
cat("=== IBS的95% Bootstrap置信区间 ===\n\n")

for(i in 1:length(models_test)) {
  model_name <- names(models_test)[i]
  
  # 获取原始IBS值
  original_ibs_test <- ibs_scores_test[model_name, ]
  if(is.matrix(original_ibs_test) || is.data.frame(original_ibs_test)) {
    # 如果是矩阵/数据框，提取数值
    original_ibs_test <- as.numeric(original_ibs_test[1, 1])
  }
  
  # 获取bootstrap样本
  boot_samples <- boot_results_test$t[, i]
  boot_samples <- boot_samples[!is.na(boot_samples)]  # 移除NA值
  
  # 计算置信区间（百分位数法）
  ci_percentile <- quantile(boot_samples, probs = c(0.025, 0.975), na.rm = TRUE)
  
  # 计算置信区间（BCa法 - 更精确）
  ci_bca <- tryCatch({
    boot::boot.ci(boot_results_test, type = "bca", index = i)$bca[4:5]
  }, error = function(e) {
    return(c(NA, NA))
  })
  
  # 计算均值和标准误
  mean_boot_test <- mean(boot_samples, na.rm = TRUE)
  se_boot_test <- sd(boot_samples, na.rm = TRUE) / sqrt(length(boot_samples))
  
  cat(sprintf("模型: %s\n", model_name))
  cat(sprintf("  原始IBS: %.4f\n", original_ibs_test))
  cat(sprintf("  Bootstrap均值: %.4f\n", mean_boot_test))
  cat(sprintf("  Bootstrap标准误: %.4f\n", se_boot_test))
  cat(sprintf("  95%% 百分位数CI: [%.4f, %.4f]\n", 
              ci_percentile[1], ci_percentile[2]))
  
  if(!any(is.na(ci_bca))) {
    cat(sprintf("  95%% BCa CI: [%.4f, %.4f]\n", ci_bca[1], ci_bca[2]))
  }
  cat("\n")
}

# 计算Brier评分 #test cohort, clinical
bs_test_cli <- Score(
  list("Multi_Cox" = clinical_test),         # 模型列表
  formula = Surv(time, MACE) ~ 1,      # 公式
  data = data_test,                           # 数据
  times = c(12,18,24,30,36),    # 时间点
  summary = "ipa",                       # 解释变异百分比
  metrics = "Brier",
  plots = "calibration")
# 查看详细结果
print(bs_test_cli)
summary(bs_test_cli)
# 提取Brier评分表格
bs_test_cli_table <- bs_test_cli$Brier$score
print(bs_test_cli_table)

# 计算Brier评分 #test cohort, MRI
bs_test_mri <- Score(
  list("Multi_Cox" = mri_test),         # 模型列表
  formula = Surv(time, MACE) ~ 1,      # 公式
  data = data_test,                           # 数据
  times = c(12,18,24,30,36),    # 时间点
  summary = "ipa",                       # 解释变异百分比
  metrics = "Brier",
  plots = "calibration")
# 查看详细结果
print(bs_test_mri)
summary(bs_test_mri)
# 提取Brier评分表格
bs_test_mri_table <- bs_test_mri$Brier$score
print(bs_test_mri_table)

# 计算Brier评分 #test cohort, clinical + EAT
bs_test_cli_EAT <- Score(
  list("Multi_Cox" = clinical_EAT_test),         # 模型列表
  formula = Surv(time, MACE) ~ 1,      # 公式
  data = data_test,                           # 数据
  times = c(12,18,24,30,36),    # 时间点
  summary = "ipa",                       # 解释变异百分比
  metrics = "Brier",
  plots = "calibration")
# 查看详细结果
print(bs_test_cli_EAT)
summary(bs_test_cli_EAT)
# 提取Brier评分表格
bs_test_cli_EAT_table <- bs_test_cli_EAT$Brier$score
print(bs_test_cli_EAT_table)
# 绘制Brier评分图
plotBrier(bs_test_cli_EAT)
# 提取特定模型的数据
model_data_t1 <- bs_test_cli_EAT_table[bs_test_cli_EAT_table$model == "Multi_Cox", c("times", "Brier", "se")]
print(model_data_t1)
#创建绘图数据
plot_test_cli_EAT <- data.frame(
  Time = model_data_t1$times,
  Brier_Score = model_data_t1$Brier,
  SE = model_data_t1$se
)
print(plot_test_cli_EAT)
#绘制图形
ggplot(plot_test_cli_EAT, aes(x = Time, y = Brier_Score)) +
  geom_line(color = "blue", size = 1.2) +
  geom_point(color = "red", size = 3) +
  geom_errorbar(aes(ymin = Brier_Score - 1.96 * SE, 
                    ymax = Brier_Score + 1.96 * SE), 
                width = 20, color = "darkblue", alpha = 0.7) +
  labs(title = "Brier Score for Clinical + EAT Model",
       x = "Time (Months)", 
       y = "Brier Score") +
  theme_minimal()

# 计算Brier评分 #test cohort, MRI + EAT
bs_test_mri_EAT <- Score(
  list("Multi_Cox" = mri_EAT_test),         # 模型列表
  formula = Surv(time, MACE) ~ 1,      # 公式
  data = data_test,                           # 数据
  times = c(12,18,24,30,36),    # 时间点
  summary = "ipa",                       # 解释变异百分比
  metrics = "Brier",
  plots = "calibration")
# 查看详细结果
print(bs_test_mri_EAT)
summary(bs_test_mri_EAT)
# 提取Brier评分表格
bs_test_mri_EAT_table <- bs_test_mri_EAT$Brier$score
print(bs_test_mri_EAT_table)
# 绘制Brier评分图
plotBrier(bs_test_mri_EAT)
# 提取特定模型的数据
model_data_t2 <- bs_test_mri_EAT_table[bs_test_mri_EAT_table$model == "Multi_Cox", c("times", "Brier", "se")]
print(model_data_t2)
#创建绘图数据
plot_test_mri_EAT <- data.frame(
  Time = model_data_t2$times,
  Brier_Score = model_data_t2$Brier,
  SE = model_data_t2$se
)
print(plot_test_mri_EAT)
#绘制图形
ggplot(plot_test_mri_EAT, aes(x = Time, y = Brier_Score)) +
  geom_line(color = "blue", size = 1.2) +
  geom_point(color = "red", size = 3) +
  geom_errorbar(aes(ymin = Brier_Score - 1.96 * SE, 
                    ymax = Brier_Score + 1.96 * SE), 
                width = 20, color = "darkblue", alpha = 0.7) +
  labs(title = "Brier Score for MRI + EAT Model",
       x = "Time (Months)", 
       y = "Brier Score") +
  theme_minimal()

#ROC curves
library(timeROC)
library(survival)


#验证队列中Clinical与Clinical+EAT模型的对比
ROC.cli.test <- timeROC(T=data_test$time,
                       delta=data_test$MACE,   
                       marker=data_test$lp_cl,   
                       cause=1,                
                       weighting="marginal",   
                       times=23,
                       ROC = TRUE,
                       iid=TRUE)
ROC.cli_eat.test <- timeROC(T=data_test$time,
                           delta=data_test$MACE,   
                           marker=data_test$lp_cl_eat,   
                           cause=1,                
                           weighting="marginal",   
                           times=23,
                           ROC = TRUE,
                           iid=TRUE)
par(bg = "#F0F8FF")
dev.off()
plot(1, type = "n", 
     xlim = c(0, 1), ylim = c(0, 1),
     xlab = "1 - Specificity", 
     ylab = "Sensitivity",
     main = "ROC Curve at 30 months",
     cex.lab = 1.2, font.lab = 2)
grid()
abline(0, 1, col = "gray", lty = 2)
plot(ROC.cli.test, time = 23, col="#0000BB", lwd=2, title = F)
plot(ROC.cli_eat.test, time = 23, col="#E41A1C", lwd=2, add = T)
legend("bottomright",
       c(paste0("Clinical Risk: ",round(ROC.cli.test[["AUC"]][2],3)),
         paste0("Clinical+EAT Risk: ",round(ROC.cli_eat.test[["AUC"]][2],3))),
       col=c("#0000BB","#E41A1C"),
       lty=1, lwd=2,bty = "n")

#验证队列中MRI与MRI+EAT模型的对比
ROC.mr.test <- timeROC(T=data_test$time,
                       delta=data_test$MACE,   
                       marker=data_test$lp_mr,   
                       cause=1,                
                       weighting="marginal",   
                       times=23,
                       ROC = TRUE,
                       iid=TRUE)
ROC.mr_eat.test <- timeROC(T=data_test$time,
                           delta=data_test$MACE,   
                           marker=data_test$lp_mr_eat,   
                           cause=1,                
                           weighting="marginal",   
                           times=23,
                           ROC = TRUE,
                           iid=TRUE)
plot(ROC.mr.test, time = 23, col="#0000BB", lwd=2, title = "")
plot(ROC.mr_eat.test, time = 23, col="#E41A1C", lwd=2, add = T)
legend("bottomright",
       c(paste0("MRI Risk Score: ",round(ROC.mr.test[["AUC"]][2],3)),
         paste0("MRI Risk + EAT: ",round(ROC.mr_eat.test[["AUC"]][2],3))),
       col=c("#0000BB","#E41A1C"),
       lty=1, lwd=2,bty = "n")

#原始radiomics features的组间比较
library(foreign)
library(tableone)
dput(names(data_rad))
#将所有变量定义为allVars
radiomics <- c("original_gldm", "log_Kurtosis", "log_Idn_3", "log_ZonePercentage", 
               "log_SmallDependenceEmphasis", "wavelet_3")
bb_rad <- c("log_Kurtosis")
tab_rad <- CreateTableOne(vars = radiomics,strata = "MACE",data = data_rad,
                       addOverall = F)
tab_rad <- print(tab_rad, nonnormal=bb_rad, quote = FALSE,
              noSpaces = T, printToggle = F, showAllLevels = T)
print(tab_rad)

library(ggplot2)
library(ggpubr)
library(dplyr)
# 完整美化版本
violin1 <- ggplot(data_rad, aes(x = MACE, y = original_gldm, fill = MACE)) +
  
  # 小提琴图图层
  geom_violin(alpha = 0.8, 
              trim = FALSE,
              width = 0.8) +     # 边框粗细
  
  # 箱线图叠加
  geom_boxplot(width = 0.15, 
               fill = "white", 
               alpha = 0.8,
               color = "black",
               outlier.shape = NA) +  # 不显示异常值点
  
  # 颜色设置
  scale_fill_manual(values = c("#3366CC", "#CC3333")) +  # 专业配色
  scale_color_manual(values = c("#3366CC", "#CC3333")) +
  
  # 主题美化
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 11),
    legend.position = "none",  # 移除图例
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  
  scale_x_discrete(
    labels = c("0" = "MACE -", "1" = "MACE +")
  ) +
  theme(
    axis.line = element_line(color = "black", size = 0.5),
    axis.ticks = element_line(color = "black", size = 0.5),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    axis.text.x = element_text(
      face = "bold",       # 字体粗细
      color = "black",     # 字体颜色
    ),
    axis.text.y = element_text(
      face = "plain",      # 正常粗细
      color = "black"
    ),
  )+
  
  # 坐标轴标签
  labs(title = " ",
       x = "Groups",
       y = "Original GLDM SDE",
       caption = " ") +
  
  # 添加统计检验结果
  stat_compare_means(
    method = "t.test",  # 使用t检验，也可用"wilcox.test"
    label = "p.format", # 显示p值格式
    label.x = 1.35,      # p值位置x坐标
    label.y = max(data_rad$original_gldm) * 1.03,  # p值位置y坐标
    color = "black"
  )

# 显示图形
print(violin1)

violin2 <- ggplot(data_rad, aes(x = MACE, y = log_Kurtosis, fill = MACE)) +
  
  # 小提琴图图层
  geom_violin(alpha = 0.8, 
              trim = FALSE,
              width = 0.8,  # 调整宽度
              size = 0.5) +     # 边框粗细
  
  # 箱线图叠加
  geom_boxplot(width = 0.15, 
               fill = "white", 
               alpha = 0.8,
               color = "black",
               size = 0.5,
               outlier.shape = NA) +
  
  # 颜色设置
  scale_fill_manual(values = c("#8FBC8F", "#FFB6C1")) +  # 专业配色
  scale_color_manual(values = c("#8FBC8F", "#FFB6C1")) +
  
  # 主题美化
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 11),
    legend.position = "none",  # 移除图例
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  
  scale_x_discrete(
    labels = c("0" = "MACE -", "1" = "MACE +")
  ) +
  theme(
    axis.line = element_line(color = "black", size = 0.5),
    axis.ticks = element_line(color = "black", size = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    axis.text.x = element_text(
      size = 13,           # 字体大小
      face = "bold",       # 字体粗细
      color = "black",     # 字体颜色
    ),
    axis.text.y = element_text(
      size = 12,
      face = "plain",      # 正常粗细
      color = "black"
    ),
  )+
  
  # 坐标轴标签
  labs(title = " ",
       x = " ",
       y = "LoG 1mm Kurtosis",
       caption = " ") +
  
  # 添加统计检验结果
  stat_compare_means(
    method = "wilcox.test",  # 使用t检验，也可用"wilcox.test"
    label = "p.format", # 显示p值格式
    label.x = 1.35,      # p值位置x坐标
    label.y = max(data_rad$log_Kurtosis) * 1.03,  # p值位置y坐标
    size = 5,
    color = "black"
  )

# 显示图形
print(violin2)

violin3 <- ggplot(data_rad, aes(x = MACE, y = log_Idn, fill = MACE)) +
  
  # 小提琴图图层
  geom_violin(alpha = 0.8, 
              trim = FALSE,
              width = 0.8,  # 调整宽度
              size = 0.5) +     # 边框粗细
  
  # 箱线图叠加
  geom_boxplot(width = 0.15, 
               fill = "white", 
               alpha = 0.8,
               color = "black",
               size = 0.5,
               outlier.shape = NA) +
  
  # 颜色设置
  scale_fill_manual(values = c("#8FBC8F", "#FFB6C1")) +  # 专业配色
  scale_color_manual(values = c("#8FBC8F", "#FFB6C1")) +
  
  # 主题美化
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 11),
    legend.position = "none",  # 移除图例
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  ylim(0.85,1)+
  scale_x_discrete(
    labels = c("0" = "MACE -", "1" = "MACE +")
  ) +
  theme(
    axis.line = element_line(color = "black", size = 0.5),
    axis.ticks = element_line(color = "black", size = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    axis.text.x = element_text(
      size = 13,           # 字体大小
      face = "bold",       # 字体粗细
      color = "black",     # 字体颜色
    ),
    axis.text.y = element_text(
      size = 12,
      face = "plain",      # 正常粗细
      color = "black"
    ),
  )+
  
  # 坐标轴标签
  labs(title = " ",
       x = " ",
       y = "LoG 1mm Idn",
       caption = " ") +
  
  # 添加统计检验结果
  stat_compare_means(
    method = "t.test",  # 使用t检验，也可用"wilcox.test"
    label = "p.format", # 显示p值格式
    label.x = 1.35,      # p值位置x坐标
    label.y = max(data_rad$log_Idn)*1.03,  # p值位置y坐标
    size = 5,
    color = "black"
  )

# 显示图形
print(violin3)

violin4 <- ggplot(data_rad, aes(x = MACE, y = log_ZonePercentage, fill = MACE)) +
  
  # 小提琴图图层
  geom_violin(alpha = 0.8, 
              trim = FALSE,
              width = 0.8) +     # 边框粗细
  
  # 箱线图叠加
  geom_boxplot(width = 0.15, 
               fill = "white", 
               alpha = 0.8,
               color = "black",
               outlier.shape = NA) +
  
  # 颜色设置
  scale_fill_manual(values = c("#3366CC", "#CC3333")) +  # 专业配色
  scale_color_manual(values = c("#3366CC", "#CC3333")) +
  
  # 主题美化
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 11),
    legend.position = "none",  # 移除图例
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
 
  scale_x_discrete(
    labels = c("0" = "MACE -", "1" = "MACE +")
  ) +
  theme(
    axis.line = element_line(color = "black", size = 0.5),
    axis.ticks = element_line(color = "black", size = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    axis.text.x = element_text(
      size = 13,           # 字体大小
      face = "bold",       # 字体粗细
      color = "black",     # 字体颜色
    ),
    axis.text.y = element_text(
      face = "plain",      # 正常粗细
      color = "black"
    ),
  )+
  
  # 坐标轴标签
  labs(title = " ",
       x = "Groups",
       y = "LoG 1mm ZP",
       caption = " ") +
  
  # 添加统计检验结果
  stat_compare_means(
    method = "t.test",  # 使用t检验，也可用"wilcox.test"
    label = "p.format", # 显示p值格式
    label.x = 1.35,      # p值位置x坐标
    label.y = max(data_rad$log_ZonePercentage)*1.03,  # p值位置y坐标
    color = "black"
  )

# 显示图形
print(violin4)

violin5 <- ggplot(data_rad, aes(x = MACE, y = log_SmallDependenceEmphasis, fill = MACE)) +
  
  # 小提琴图图层
  geom_violin(alpha = 0.8, 
              trim = FALSE,
              width = 0.8) +     # 边框粗细
  
  # 箱线图叠加
  geom_boxplot(width = 0.15, 
               fill = "white", 
               alpha = 0.8,
               color = "black",
               outlier.shape = NA) +
  
  # 颜色设置
  scale_fill_manual(values = c("#3366CC", "#CC3333")) +  # 专业配色
  scale_color_manual(values = c("#3366CC", "#CC3333")) +
  
  # 主题美化
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 11),
    legend.position = "none",  # 移除图例
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  ylim(0.2, 0.8)+
  scale_x_discrete(
    labels = c("0" = "MACE -", "1" = "MACE +")
  ) +
  theme(
    axis.line = element_line(color = "black", size = 0.5),
    axis.ticks = element_line(color = "black", size = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    axis.text.x = element_text(           # 字体大小
      face = "bold",       # 字体粗细
      color = "black",     # 字体颜色
    ),
    axis.text.y = element_text(
      face = "plain",      # 正常粗细
      color = "black"
    ),
  )+
  
  # 坐标轴标签
  labs(title = " ",
       x = "Groups",
       y = "LoG 1mm SDE",
       caption = " ") +
  
  # 添加统计检验结果
  stat_compare_means(
    method = "t.test",  # 使用t检验，也可用"wilcox.test"
    label = "p.format", # 显示p值格式
    label.x = 1.35,      # p值位置x坐标
    label.y = max(data_rad$log_SmallDependenceEmphasis)*1.12,  # p值位置y坐标
    color = "black"
  )

# 显示图形
print(violin5)

violin6 <- ggplot(data_rad, aes(x = MACE, y = wavelet, fill = MACE)) +
  
  # 小提琴图图层
  geom_violin(alpha = 0.8, 
              trim = FALSE,
              width = 0.8,  # 调整宽度
              size = 0.5) +     # 边框粗细
  
  # 箱线图叠加
  geom_boxplot(width = 0.15, 
               fill = "white", 
               alpha = 0.8,
               color = "black",
               size = 0.5,
               outlier.shape = NA) +
  
  # 颜色设置
  scale_fill_manual(values = c("#8FBC8F", "#FFB6C1")) +  # 专业配色
  scale_color_manual(values = c("#8FBC8F", "#FFB6C1")) +
  
  # 主题美化
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 11),
    legend.position = "none",  # 移除图例
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", color = NA)
  ) +

  scale_x_discrete(
    labels = c("0" = "MACE -", "1" = "MACE +")
  ) +
  theme(
    axis.line = element_line(color = "black", size = 0.5),
    axis.ticks = element_line(color = "black", size = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = "white"),
    axis.text.x = element_text(
      size = 13,           # 字体大小
      face = "bold",       # 字体粗细
      color = "black",     # 字体颜色
    ),
    axis.text.y = element_text(
      size = 12,
      face = "plain",      # 正常粗细
      color = "black"
    ),
  )+
  
  # 坐标轴标签
  labs(title = " ",
       x = " ",
       y = "wLLL IDN",
       caption = " ") +
  
  # 添加统计检验结果
  stat_compare_means(
    method = "t.test",  # 使用t检验，也可用"wilcox.test"
    label = "p.format", # 显示p值格式
    label.x = 1.35,      # p值位置x坐标
    label.y = max(data_rad$wavelet)*1.03,  # p值位置y坐标
    size = 5,
    color = "black"
  )

# 显示图形
print(violin6)