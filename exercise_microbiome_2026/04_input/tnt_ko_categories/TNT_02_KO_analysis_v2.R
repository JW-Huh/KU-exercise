# Analyzed by Nayun Kim
# CNU Translational Microbiome Lab.

# ==================== 0. Setting ====================

# ---------- 0-1. Directory setting ----------
# setwd("<project folder>")
options(java.parameters = "-Xmx64g", stringsAsFactors = F)

library(tidyverse)
library(magrittr)
library(ggpubr)
library(ggforce)
library(purrr)
library(broom)
library(ggrepel)
library(vegan)
library(ComplexHeatmap)
library(circlize)
library(KEGGREST)

# ---------- 0-2. Rdata ----------
# Rdata
# load("RData/01_Diversity 260609.RData")
load("RData/02_KO 260624.RData")

# ---------- 0-3. Function ----------
# p-value 라벨 포맷 함수
fmt_pval <- function(p) {
  if (p < 0.001) return("p < 0.001")
  sprintf("p = %.3f", p)
}

# ---------- 0-4. Palette ----------
# 그룹별 색상
group_colors <- c("pCR" = "#4FAE9A", "non-pCR" = "#DE7872")
stage_colors <- c("early" = "#D9E7F5", "advanced" = "#7FA7D6")
score_colors <- c("0" = "#FFFFFF", "1" = "#E0C08B", "2" = "#C78E3D", "3" = "#8C6B47")

# ==================== 0. Importing ====================

# ---------- 0-1. KO data ----------
# 원본 데이터
ko <- read_tsv("Input/merged_genefamilies_KO_named.tsv") %>% 
  separate(`# Gene Family`,
           # KO name과 Taxon 분리
           into = c("KO", "Taxon"),
           sep = "\\|",
           fill = "right",
           extra = "merge") %>% 
  mutate(# Taxon에서 genus와 species 분리
         Genus  = str_extract(Taxon, "(?<=g__)[^\\.]+"),
         Species = str_extract(Taxon, "(?<=s__)[^\\.]+")) %>%
  as.data.frame() %>% 
  relocate(c(Genus, Species), .after = KO) %>% 
  select(-Taxon); head(ko)

# ---------- 0-2. KO total data ----------
ko_total <- ko %>% 
  filter(!KO %in% c("UNMAPPED", "UNGROUPED") & is.na(Genus)) %>% 
  select(KO, all_of(m$SampleID)) %>%
  distinct(KO, .keep_all = TRUE) %>% 
  column_to_rownames("KO") %>% 
  t() %>% 
  as.data.frame() %>% 
  rownames_to_column("SampleID") %>% 
  left_join(m %>% select(SampleID, TNT, TRG_1, Pre_Op_Tstage_bin, TRG_score), by = "SampleID") %>%
  mutate(Tstage = factor(case_when(Pre_Op_Tstage_bin == "0"  ~ "early",
                                   Pre_Op_Tstage_bin == "1" ~ "advanced"),
                         levels = c("early", "advanced")),
         TRG_1 = factor(TRG_1, levels = c("pCR", "non-pCR"))) %>% 
  select(-Pre_Op_Tstage_bin) %>% 
  relocate(TNT, TRG_1, Tstage, TRG_score, .after = SampleID); ko_total

ko_cols <- colnames(ko_total[, -c(1:5)])

# Before samples
ko_before_prev <- ko_total %>% 
  filter(TNT == "Before") %>% 
  select(all_of(ko_cols)) %>% 
  summarise(across(everything(), ~ sum(.x > 0, na.rm = TRUE))) %>% 
  pivot_longer(everything(),
               names_to = "KO",
               values_to = "Prevalence"); ko_before_prev

ko_before_cols <- ko_before_prev %>% 
  # >= 50% prevalence among before samples
  filter(Prevalence >= round(26 * 0.5)) %>% 
  pull(KO); ko_before_cols # 3509

ko_before_cols_0.1 <- ko_before_prev %>% 
  # >= 10% prevalence among before samples
  filter(Prevalence >= round(26 * 0.1)) %>% 
  pull(KO); ko_before_cols_0.1 # 4942

ko_total_before <- ko_total %>% 
  filter(TNT == "Before") %>% 
  select(SampleID, TRG_1, Tstage, TRG_score, all_of(ko_before_cols)); ko_total_before

ko_total_before_0.1 <- ko_total %>% 
  filter(TNT == "Before") %>% 
  select(SampleID, TRG_1, Tstage, TRG_score, all_of(ko_before_cols_0.1)); ko_total_before_0.1

saveRDS(ko_total_before_0.1, file = "RData/ko-prev-0.1-before.RDS")

# Ongoing samples
ko_ongoing_prev <- ko_total %>% 
  filter(TNT == "Ongoing") %>% 
  select(all_of(ko_cols)) %>% 
  summarise(across(everything(), ~ sum(.x > 0, na.rm = TRUE))) %>% 
  pivot_longer(everything(),
               names_to = "KO",
               values_to = "Prevalence"); ko_ongoing_prev

ko_ongoing_cols <- ko_ongoing_prev %>% 
  # >= 50% prevalence among ongoing samples
  filter(Prevalence >= round(16 * 0.5)) %>% 
  pull(KO); ko_ongoing_cols # 3453

ko_ongoing_cols_0.1 <- ko_ongoing_prev %>% 
  # >= 10% prevalence among ongoing samples
  filter(Prevalence >= round(16 * 0.1)) %>% 
  pull(KO); ko_ongoing_cols_0.1 # 4665

ko_total_ongoing <- ko_total %>% 
  filter(TNT == "Ongoing") %>% 
  select(SampleID, TRG_1, Tstage, TRG_score, all_of(ko_ongoing_cols)); ko_total_ongoing

ko_total_ongoing_0.1 <- ko_total %>% 
  filter(TNT == "Ongoing") %>% 
  select(SampleID, TRG_1, Tstage, TRG_score, all_of(ko_ongoing_cols_0.1)); ko_total_ongoing_0.1

saveRDS(ko_total_ongoing_0.1, file = "RData/ko-prev-0.1-ongoing.RDS")

# Paired sample ID and cols
mp <- m %>%
  group_by(SNU_ID) %>%
  filter(n_distinct(SampleID) == 2) %>%
  ungroup(); mp

ko_paired_cols <- intersect(ko_before_cols, ko_ongoing_cols)

# Paired before
ko_paired_before <- mp %>% 
  select(SampleID, SNU_ID) %>% 
  left_join(ko_total_before, by = "SampleID") %>% 
  drop_na() %>% 
  select(SampleID, SNU_ID, TRG_1, Tstage, TRG_score, all_of(ko_paired_cols)); ko_paired_before

# Paired ongoing
ko_paired_ongoing <- mp %>% 
  select(SampleID, SNU_ID) %>% 
  left_join(ko_total_ongoing, by = "SampleID") %>% 
  drop_na() %>% 
  select(SampleID, SNU_ID, TRG_1, Tstage, TRG_score, all_of(ko_paired_cols)); ko_paired_ongoing

# ---------- 0-3. KO stratified data ----------
ko_strat <- ko %>% 
  select(KO, Genus, Species, all_of(m$SampleID)) %>% 
  filter(!is.na(Genus),
         !KO %in% c("UNMAPPED", "UNGROUPED"),
         !grepl("^\\d+(\\.\\d+)*: Deleted entry$", KO)) %>% 
  pivot_longer(cols = all_of(m$SampleID),
               names_to = "SampleID",
               values_to = "Abundance") %>% 
  left_join(ko_total %>% select(SampleID, TNT), by = "SampleID"); ko_strat

# Before samples
ko_strat_before <- ko_strat %>% 
  filter(TNT == "Before", KO %in% ko_before_cols) %>% 
  mutate(KO = paste(KO, Species, sep = "|")) %>% 
  select(-Genus, -Species, -TNT) %>% 
  pivot_wider(names_from = "KO",
              values_from = "Abundance") %>% 
  left_join(ko_total_before %>% select(SampleID, TRG_1, Tstage, TRG_score)); ko_strat_before

# Ongoing_before
ko_strat_ongoing <- ko_strat %>% 
  filter(TNT == "Ongoing", KO %in% ko_ongoing_cols) %>% 
  mutate(KO = paste(KO, Species, sep = "|")) %>% 
  select(-Genus, -Species, -TNT) %>% 
  pivot_wider(names_from = "KO",
              values_from = "Abundance") %>% 
  left_join(ko_total_ongoing %>% select(SampleID, TRG_1, Tstage, TRG_score)); ko_strat_ongoing

# ==================== 1. PCoA ====================

# ---------- 1-1. Data frame ----------
head(ko_total_before)

# TRG_1 변수
trg_var <- factor(ko_total_before$TRG_1)

# 분산이 0인 column 이름 추출
zero_var_cols <- ko_total_before %>% 
  select(-TRG_1, -Tstage, -TRG_score, -SampleID) %>% 
  select(where(~ var(.x, na.rm = T) == 0)) %>% 
  names()

# 제거된 ECs
if(length(zero_var_cols) > 0)
  cat("제거된 zero-variance 컬럼:", paste(zero_var_cols, collapse = ", "), "\n")

ko_nonzero <- ko_total_before %>% 
  select(-TRG_1, -Tstage, -TRG_score, -all_of(zero_var_cols)) %>% 
  column_to_rownames("SampleID") %>% 
  # 분산이 있는 데이터만 선택
  select(where(~ var(.x, na.rm = T) > 0)) %>% 
  # NA 값을 평균 값으로 치환
  mutate(across(everything(), ~ replace(.x, is.na(.x), mean(.x, na.rm = T)))); dim(ko_nonzero) # 26 * 3509

# ---------- 1-2. Distance/PERMANOVA ----------
# Distance matrix 계산
# - Bray-Curtis: 생태학적 데이터에 가장 널리 사용
# - Euclidean: 표준화된 데이터에 사용 가능
dist_ko <- vegdist(ko_nonzero, method = "bray")

# PERMANOVA (adonis2)
# - by = "margin": 각 변수의 독립적 기여도 평가
# - permutations = 9999: 충분한 순열 수 (논문 기준)
set.seed(123)
perm_ko <- adonis2(dist_ko ~ trg_var,
                   permutations = 9999,
                   by           = "margin")

# 핵심 결과 추출
r2_ko <- round(perm_ko["trg_var", "R2"], 4); r2_ko # 0.032
pv_ko <- perm_ko["trg_var", "Pr(>F)"]; pv_ko # 0.6021

# ---------- 1-3. PERMDISP ----------
# 분산 동질성 검정
# - PERMANOVA 유의성 해석 전 필수 가정 확인
# - p > 0.05: 두 그룹의 분산이 동질 > PERMANOVA 결과 신뢰 가능
set.seed(123)
disp_ko <- betadisper(dist_ko, trg_var)
disp_test_ko <- permutest(disp_ko, permutations = 9999)

# 핵심 결과 추출
pv_disp_ko <- disp_test_ko$tab["Groups", "Pr(>F)"]; pv_disp_ko # 0.0255

# ---------- 1-4. PCoA ----------
# Visualization
# - cmdscale(): stats 기본 함수, 외부 패키지 불필요
pcoa_ko <- cmdscale(dist_ko, k = 2, eig = T)

# 분산 설명 비율
eig_ko   <- pcoa_ko$eig
eig_ko   <- ifelse(eig_ko < 0, 0, eig_ko) # 음수 고유값 보정
pcoa1_ko <- round(eig_ko[1]/ sum(eig_ko) * 100, 1)
pcoa2_ko <- round(eig_ko[2]/ sum(eig_ko) * 100, 1)

# 데이터프레임
pcoa_ko_df <- data.frame(PCoA1    = pcoa_ko$points[, 1],
                         PCoA2    = pcoa_ko$points[, 2],
                         Group    = trg_var,
                         SampleID = ko_total_before$SampleID)

# Plot
p_pcoa_ko <- pcoa_ko_df %>% 
  ggplot(aes(x = PCoA1, y = PCoA2, fill = Group)) +
  # stat_ellipse(geom = "polygon", type = "t", level = 0.90, alpha = 0.08, linewidth = 0.5, linetype = "dotted") +
  geom_point(aes(color = Group), shape = 21, size = 3.5, stroke = 0.9, alpha = 0.9) +
  geom_text_repel(aes(label = SampleID), size = 2.8, color = "gray30",
                  box.padding = 0.4,
                  max.overlaps = 20,
                  segment.color = "gray70",
                  segment.size = 0.3,
                  show.legend = FALSE) +
  # PERMANOVA 결과
  annotate("text", x = -0.3, y = Inf, hjust = 0, vjust = 1.3,
           label = sprintf("PERMANOVA (Bray-Curtis)\nR2 = %.4f\n%s", r2_ko, fmt_pval(pv_ko)),
           size = 3.2, fontface = "plain") +
  scale_fill_manual(values  = group_colors) +
  scale_color_manual(values = group_colors) +
  # geom_hline(yintercept = 0, linetype = "dashed", color = "gray85", linewidth = 0.3) +
  # geom_vline(xintercept = 0, linetype = "dashed", color = "gray85", linewidth = 0.3) +
  labs(x = sprintf("PCoA1 (%.1f%%)", pcoa1_ko),
       y = sprintf("PCoA2 (%.1f%%)", pcoa2_ko)) +
  theme_classic2() +
  theme(aspect.ratio = 1, 
        legend.position  = "bottom",
        legend.title = element_text(face = "bold"),
        axis.text = element_blank(),
        axis.ticks = element_blank(), 
        axis.title = element_text(face = "bold")); p_pcoa_ko

ggsave("Figure/02 Gene/01-1-ko-pcoa.svg",
       plot = p_pcoa_ko, width = 6, height = 6, device = "svg")

# ==================== 2. Wilcoxon ====================

# ---------- 2-1. Wilcoxon test ----------
### Before
wilcoxon_before <- ko_total_before %>% 
  pivot_longer(cols = all_of(ko_before_cols),
               names_to = "KO",
               values_to = "Abundance") %>% 
  group_by(KO) %>% 
  summarise(# Wilcoxon test 계산
    Wilcoxon_p = wilcox.test(Abundance[TRG_1 == "pCR"], Abundance[TRG_1 == "non-pCR"])$p.value,
    # CR 내 평균 풍부도
    CR_mean = mean(Abundance[TRG_1 == "pCR"], na.rm = T),
    # nonCR 내 평균 풍부도
    nonCR_mean = mean(Abundance[TRG_1 == "non-pCR"], na.rm = T),
    # 전체 평균 풍부도
    Mean_abun = mean(Abundance, na.rm = T),
    .groups = "drop") %>% 
  mutate(Log2FC = log2((CR_mean) / (nonCR_mean))) %>% 
  arrange(Wilcoxon_p)

wilcoxon_before %>% filter(Wilcoxon_p < 0.01)
#   KO                                                             Wilcoxon_p CR_mean nonCR_mean Mean_abun Log2FC
# 1 K13280: signal peptidase, endoplasmic reticulum-type [EC:3.4.…   0.000301   11.6        4.45      7.46  1.38 
# 2 K06406: stage V sporulation protein AD                           0.00247     9.26       3.82      6.12  1.28 
# 3 K05942: NO_NAME                                                  0.00309    10.3        3.03      6.09  1.76 
# 4 K20491: lantibiotic transport system permease protein            0.00365    11.8        3.55      7.05  1.73 
# 5 K07192: flotillin                                                0.00368    15.4        3.52      8.54  2.13 
# 6 K06926: NO_NAME                                                  0.00428     7.75       2.34      4.63  1.73 
# 7 K13542: uroporphyrinogen III methyltransferase / synthase [EC…   0.00446     7.11       2.96      4.72  1.26 
# 8 K06919: NO_NAME                                                  0.00538    61.2       33.2      45.0   0.884
# 9 K02406: flagellin                                                0.00692     5.22       1.95      3.34  1.42 
# 10 K09759: nondiscriminating aspartyl-tRNA synthetase [EC:6.1.1.…   0.00695     7.43       2.55      4.61  1.55 
# 11 K03415: two-component system, chemotaxis family, response reg…   0.00770     7.43       2.98      4.86  1.32 
# 12 K06283: putative DeoR family transcriptional regulator, stage…   0.00770     7.10       2.83      4.64  1.33 
# 13 K09749: hypothetical protein                                     0.00770     7.51       2.66      4.71  1.49

-log10(0.01) # 2

# write.csv(wilcoxon_before, file = "Data/260614 Wilcoxon - ko (before).csv", row.names = FALSE)

### Ongoing
wilcoxon_ongoing <- ko_total_ongoing %>% 
  pivot_longer(cols = all_of(ko_ongoing_cols),
               names_to = "KO",
               values_to = "Abundance") %>% 
  group_by(KO) %>% 
  summarise(# Wilcoxon test 계산
    Wilcoxon_p = wilcox.test(Abundance[TRG_1 == "pCR"], Abundance[TRG_1 == "non-pCR"])$p.value,
    # CR 내 평균 풍부도
    CR_mean = mean(Abundance[TRG_1 == "pCR"], na.rm = T),
    # nonCR 내 평균 풍부도
    nonCR_mean = mean(Abundance[TRG_1 == "non-pCR"], na.rm = T),
    # 전체 평균 풍부도
    Mean_abun = mean(Abundance, na.rm = T),
    .groups = "drop") %>% 
  mutate(Log2FC = log2((CR_mean) / (nonCR_mean))) %>% 
  arrange(Wilcoxon_p)

wilcoxon_ongoing %>% filter(Wilcoxon_p < 0.01)
# KO                                                             Wilcoxon_p CR_mean nonCR_mean Mean_abun Log2FC
# 1 K01895: acetyl-CoA synthetase [EC:6.2.1.1]                        0.00122 8.68e-1       5.35     3.39   -2.62
# 2 K00901: diacylglycerol kinase (ATP) [EC:2.7.1.107]                0.00332 1.06e+0       6.73     4.25   -2.67
# 3 K05796: electron transport protein HydN                           0.00332 4.71e-1       6.75     4.00   -3.84
# 4 K01580: glutamate decarboxylase [EC:4.1.1.15]                     0.00524 8.27e-1       3.78     2.49   -2.19
# 5 K03750: molybdopterin biosynthesis protein MoeA                   0.00524 1.54e+0       4.07     2.96   -1.40
# 6 K08298: crotonobetainyl-CoA:carnitine CoA-transferase             0.00524 9.68e-1       5.69     3.63   -2.56
# 7 K03592: PmbA protein                                              0.00588 1.14e-1       1.13     0.685  -3.31
# 8 K03736: ethanolamine ammonia-lyase small subunit [EC:4.3.1.7]     0.00588 6.98e-1       3.37     2.20   -2.27
# 9 K01066: esterase / lipase                                         0.00787 7.64e-1       5.21     3.27   -2.77
# 10 K02195: heme exporter protein C                                   0.00787 7.36e-1       3.43     2.25   -2.22
# 11 K06162: alpha-D-ribose 1-methylphosphonate 5-triphosphate dip…    0.00787 5.12e-1       4.04     2.50   -2.98
# 12 K06282: hydrogenase small subunit [EC:1.12.99.6]                  0.00787 4.99e-1       5.72     3.44   -3.52
# 13 K06919: NO_NAME                                                   0.00787 5.83e+1      27.9     41.2     1.06
# 14 K15583: oligopeptide transport system ATP-binding protein         0.00787 7.34e+0       3.29     5.06    1.16
# 15 K01612: 4-hydroxybenzoate decarboxylase [EC:4.1.1.61]             0.00931 5.80e-3       2.02     1.14   -8.45
# 16 K07136: NO_NAME                                                   0.00931 4.76e-3       1.93     1.09   -8.66

-log10(0.01) # 2

# write.csv(wilcoxon_ongoing, file = "Data/260614 Wilcoxon - ko (ongoing).csv", row.names = FALSE)

# ---------- 2-1-1. Wilcoxon test (prev 10%) ----------
### Before
wilcoxon_before_0.1 <- ko_total_before_0.1 %>% 
  pivot_longer(cols = all_of(ko_before_cols_0.1),
               names_to = "KO",
               values_to = "Abundance") %>% 
  group_by(KO) %>% 
  summarise(# Wilcoxon test 계산
    Wilcoxon_p = wilcox.test(Abundance[TRG_1 == "pCR"], Abundance[TRG_1 == "non-pCR"])$p.value,
    # CR 내 평균 풍부도
    CR_mean = mean(Abundance[TRG_1 == "pCR"], na.rm = T),
    # nonCR 내 평균 풍부도
    nonCR_mean = mean(Abundance[TRG_1 == "non-pCR"], na.rm = T),
    # 전체 평균 풍부도
    Mean_abun = mean(Abundance, na.rm = T),
    .groups = "drop") %>% 
  mutate(Log2FC = log2((CR_mean) / (nonCR_mean))) %>% 
  arrange(Wilcoxon_p)

saveRDS(wilcoxon_before_0.1, file = "RData/ko-wilcoxon-0.1-before.RDS")

wilcoxon_before_0.1 %>% filter(Wilcoxon_p < 0.01)
#   KO                                                                                Wilcoxon_p CR_mean nonCR_mean Mean_abun Log2FC
# 1 K13280: signal peptidase, endoplasmic reticulum-type [EC:3.4.-.-]                   0.000301 11.6        4.45      7.46    1.38 
# 2 K06406: stage V sporulation protein AD                                              0.00247   9.26       3.82      6.12    1.28 
# 3 K01932: NO_NAME                                                                     0.00277   0.132      0.0214    0.0683  2.63 
# 4 K05942: NO_NAME                                                                     0.00309  10.3        3.03      6.09    1.76 
# 5 K20491: lantibiotic transport system permease protein                               0.00365  11.8        3.55      7.05    1.73 
# 6 K07192: flotillin                                                                   0.00368  15.4        3.52      8.54    2.13 
# 7 K06926: NO_NAME                                                                     0.00428   7.75       2.34      4.63    1.73 
# 8 K13542: uroporphyrinogen III methyltransferase / synthase [EC:2.1.1.107 4.2.1.75]   0.00446   7.11       2.96      4.72    1.26 
# 9 K06919: NO_NAME                                                                     0.00538  61.2       33.2      45.0     0.884
# 10 K02406: flagellin                                                                  0.00692   5.22       1.95      3.34    1.42 
# 11 K09759: nondiscriminating aspartyl-tRNA synthetase [EC:6.1.1.23]                   0.00695   7.43       2.55      4.61    1.55 
# 12 K19701: NO_NAME                                                                    0.00703   0.0785     0.0169    0.0430  2.22 
# 13 K03415: two-component system, chemotaxis family, response regulator CheV           0.00770   7.43       2.98      4.86    1.32 
# 14 K06283: putative DeoR family transcriptional regulator, stage III                  0.00770   7.10       2.83      4.64    1.33 
# 15 K09749: hypothetical protein                                                       0.00770   7.51       2.66      4.71    1.49

### Ongoing
wilcoxon_ongoing_0.1 <- ko_total_ongoing_0.1 %>% 
  pivot_longer(cols = all_of(ko_ongoing_cols_0.1),
               names_to = "KO",
               values_to = "Abundance") %>% 
  group_by(KO) %>% 
  summarise(# Wilcoxon test 계산
    Wilcoxon_p = wilcox.test(Abundance[TRG_1 == "pCR"], Abundance[TRG_1 == "non-pCR"])$p.value,
    # CR 내 평균 풍부도
    CR_mean = mean(Abundance[TRG_1 == "pCR"], na.rm = T),
    # nonCR 내 평균 풍부도
    nonCR_mean = mean(Abundance[TRG_1 == "non-pCR"], na.rm = T),
    # 전체 평균 풍부도
    Mean_abun = mean(Abundance, na.rm = T),
    .groups = "drop") %>% 
  mutate(Log2FC = log2((CR_mean) / (nonCR_mean))) %>% 
  arrange(Wilcoxon_p)

wilcoxon_ongoing_0.1 %>% filter(Wilcoxon_p < 0.01)
#   KO                                                                                    Wilcoxon_p  CR_mean nonCR_mean Mean_abun Log2FC
# 1 K01895: acetyl-CoA synthetase [EC:6.2.1.1]                                               0.00122  0.868         5.35     3.39   -2.62
# 2 K00901: diacylglycerol kinase (ATP) [EC:2.7.1.107]                                       0.00332  1.06          6.73     4.25   -2.67
# 3 K05796: electron transport protein HydN                                                  0.00332  0.471         6.75     4.00   -3.84
# 4 K01580: glutamate decarboxylase [EC:4.1.1.15]                                            0.00524  0.827         3.78     2.49   -2.19
# 5 K03750: molybdopterin biosynthesis protein MoeA                                          0.00524  1.54          4.07     2.96   -1.40
# 6 K08298: crotonobetainyl-CoA:carnitine CoA-transferase                                    0.00524  0.968         5.69     3.63   -2.56
# 7 K03592: PmbA protein                                                                     0.00588  0.114         1.13     0.685  -3.31
# 8 K03736: ethanolamine ammonia-lyase small subunit [EC:4.3.1.7]                            0.00588  0.698         3.37     2.20   -2.27
# 9 K01066: esterase / lipase                                                                0.00787  0.764         5.21     3.27   -2.77
# 10 K02195: heme exporter protein C                                                         0.00787  0.736         3.43     2.25   -2.22
# 11 K06162: alpha-D-ribose 1-methylphosphonate 5-triphosphate diphosphatase [EC:3.6.1.63]   0.00787  0.512         4.04     2.50   -2.98
# 12 K06282: hydrogenase small subunit [EC:1.12.99.6]                                        0.00787  0.499         5.72     3.44   -3.52
# 13 K06919: NO_NAME                                                                         0.00787 58.3          27.9     41.2     1.06
# 14 K15583: oligopeptide transport system ATP-binding protein                               0.00787  7.34          3.29     5.06    1.16
# 15 K01612: 4-hydroxybenzoate decarboxylase [EC:4.1.1.61]                                   0.00931  0.00580       2.02     1.14   -8.45
# 16 K07136: NO_NAME                                                                         0.00931  0.00476       1.93     1.09   -8.66

saveRDS(wilcoxon_ongoing_0.1, file = "RData/ko-wilcoxon-0.1-ongoing.RDS")

# ---------- 2-2. Volcano plot ----------
p_volcano_ko <- wilcoxon_before %>% 
  filter(!is.na(Wilcoxon_p)) %>% 
  mutate(# Significant metabolite 표시
    sig = ifelse(-log10(Wilcoxon_p) >= 1.5, "sig", "ns"),
    # 방향성 표시
    direction = ifelse(Log2FC > 0, "pCR_enriched", "non-pCR_enriched"),
    # 유의성/방향성 병합
    sig_dir = paste0(sig, "_", direction), 
    # sig 표시된 경우를 제외하고 모두 ns 표시
    sig_dir = ifelse(grepl("sig", sig_dir), sig_dir, "ns"), 
    # 라벨링용 이름 설정
    ID = ifelse(sig == "sig", KO, NA)) %>% 
  ggplot(aes(x = Log2FC, y = -log10(Wilcoxon_p))) +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 2, linetype = "dotted") +
  geom_point(aes(color = sig_dir), size = rel(2.5)) +
  geom_text_repel(aes(label = ID), size = rel(4)) +
  annotate("segment", x = 3.0, xend = 9, y = 4, yend = 4, arrow = arrow(length = unit(0.2, "cm"))) +
  annotate("segment", x = -4.7, xend = -9, y = 4, yend = 4, arrow = arrow(length = unit(0.2, "cm"))) +
  annotate("text", x = 0.5, y = 4, hjust = 0, label = "pCR", color = group_colors["pCR"], fontface = "bold") +
  annotate("text", x = -0.5, y = 4, hjust = 1, label = "non-pCR", color = group_colors["non-pCR"], fontface = "bold") +
  theme_classic() +
  scale_x_continuous(limits = c(-9, 9), breaks = seq(-9, 9, by = 3)) +
  scale_color_manual(values = c(sig_pCR_enriched = "#4FAE9A",
                                `sig_non-pCR_enriched` = "#DE7872",
                                ns = "gray70")) +
  theme(aspect.ratio = 1, 
        legend.position = "none") +
  labs(x = "Log2 Fold Change", y = "-Log10 P-value"); p_volcano_ko

ggsave("Figure/02 Gene/02-1-ko-volcano.svg", device = "svg", 
       plot = p_volcano_ko, width = 10, height = 10)

# ---------- 2-3. MA plot ----------
p_ma_ko <- wilcoxon_before %>% 
  mutate(# Significant metabolite 표시
    sig = ifelse(-log10(Wilcoxon_p) >= 2, "sig", "ns"),
    # 방향성 표시
    direction = ifelse(Log2FC > 0, "pCR_enriched", "non-pCR_enriched"),
    # 유의성/방향성 병합
    sig_dir = paste0(sig, "_", direction), 
    # sig 표시된 경우를 제외하고 모두 ns 표시
    sig_dir = ifelse(grepl("sig", sig_dir), sig_dir, "ns"), 
    # 라벨링용 이름 설정
    ID = ifelse(sig == "sig", KO, NA),
    Log10Mean = log10(Mean_abun)) %>% 
  ggplot(aes(x = Log10Mean, y = Log2FC)) +
  geom_point(data = ~filter(.x, sig == "ns"), color = "gray70", alpha = 0.6, size = rel(2.5)) +
  geom_point(data = ~filter(.x, sig == "sig"), aes(color = sig_dir), size = rel(2.5), alpha = 0.9) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_text_repel(aes(label = ID), size = rel(4), max.overlaps = Inf) +
  scale_color_manual(values = c(sig_pCR_enriched = "#4FAE9A",
                                `sig_non-pCR_enriched` = "#DE7872",
                                ns = "gray70")) +
  theme(aspect.ratio = 1.7, legend.position = "none") +
  theme_classic() + 
  labs(x = "Log10 Mean Abundance", y = "Log2 Fold Change"); p_ma_ko

ggsave("Figure/02 Gene/02-2-ko-ma.svg", device = "svg", 
       plot = p_ma_ko, width = 7, height = 3)

# ==================== 3. Heatmap ====================

# ---------- 3-1. Before ----------
# Data frame 준비
# Wilcoxon p-value 0.01 이하인 KO만 추출
wilcoxon_before_sig <- wilcoxon_before %>%filter(Wilcoxon_p < 0.01); wilcoxon_before_sig
wilcoxon_before_ko <- wilcoxon_before_sig %>% select(KO, Wilcoxon_p)

# 원본 데이터에서 significant KO 추출
ko_before_hmap <- ko_total_before %>% 
  select(SampleID, all_of(wilcoxon_before_ko$KO)) %>% 
  column_to_rownames("SampleID")

# 스케일링
hmap_before_ko <- t(scale(ko_before_hmap))

# 샘플 정보
before_sample_info <- ko_total_before %>% 
  select(SampleID, TRG_score, TRG_1, Tstage) %>% 
  column_to_rownames("SampleID")

# 샘플 그룹 내 hierarchical clustering
col_order_before_CR <- colnames(hmap_before_ko)[before_sample_info$TRG_1 == "pCR"][
  hclust(dist(t(hmap_before_ko[, before_sample_info$TRG_1 == "pCR"])))$order
]
col_order_before_nonCR <- rev(colnames(hmap_before_ko)[before_sample_info$TRG_1 == "non-pCR"][
  hclust(dist(t(hmap_before_ko[, before_sample_info$TRG_1 == "non-pCR"])))$order
])

# 최종 정렬 순서
final_order_before <- c(col_order_before_CR, col_order_before_nonCR)

hmap_before_final <- hmap_before_ko[, final_order_before]
before_annotation_col <- before_sample_info[final_order_before, ]

# Annotation 색상
ann_colors <- list(TRG_1 = group_colors, Tstage = stage_colors, TRG_score = score_colors)

# Annotation 정보
ha_before <- HeatmapAnnotation(df = before_annotation_col,
                               col = ann_colors,
                               annotation_name_side = "left",
                               gp = gpar(col = "black", lwd = 0.3))

# 메인 히트맵 생성
col_fun_main <- colorRamp2(c(-2, 0, 2), c("#4575b4", "#F8F8F8", "#d73027"))

set.seed(123)
hmap_main_before <- Heatmap(matrix = hmap_before_final,
                            name = "z-score",
                            col = col_fun_main,
                            top_annotation           = ha_before,
                            cluster_columns          = FALSE,
                            cluster_rows             = TRUE,
                            clustering_distance_rows = "manhattan",
                            clustering_method_rows   = "ward.D2",
                            show_column_names        = FALSE,
                            show_row_names           = TRUE,
                            row_names_gp             = gpar(fontsize = 10),
                            border                   = TRUE,
                            rect_gp                  = gpar(col = "black", lwd = 0.3),
                            # Z-score 레전드 수평 설정
                            heatmap_legend_param = list(
                              title            = "z-score",
                              title_position   = "topcenter",
                              legend_direction = "horizontal",
                              at               = c(-2, -1, 0, 1, 2),
                              labels           = c("-2", "-1", "0", "1", "2"))); hmap_main_before

# P-value 데이터 전처리
pval_before_df <- wilcoxon_before_ko %>% 
  mutate(log10_p = -log10(Wilcoxon_p),
         sig_star = case_when(Wilcoxon_p < 0.001 ~ "**",
                              Wilcoxon_p < 0.005 ~ "*",
                              TRUE ~ "")) %>% 
  column_to_rownames("KO")

# P-value 행렬 생성
# hmap_main의 행렬과 pval_matrix의 행렬 순서가 일치하도록 설정
pval_before_matrix <- matrix(pval_before_df[rownames(hmap_before_final), "log10_p"], ncol = 1, dimnames = list(rownames(hmap_before_final), "-log10(p)"))
sig_before_text <- matrix(pval_before_df[rownames(hmap_before_final), "sig_star"], ncol = 1, dimnames = list(rownames(hmap_before_final), "-log10(p)"))

pval_range <- range(pval_before_matrix, na.rm = T)
col_fun_pval <- colorRamp2(c(pval_range[1], mean(pval_range), pval_range[2]), c("white", "#92C5DE", "#2166AC"))

# P-value 타일 생성
# 자동정렬유도 포함 코드
hmap_pval_before <- Heatmap(matrix          = pval_before_matrix,
                            name            = "-log10(p)",
                            col             = col_fun_pval,
                            cluster_rows    = FALSE, # 군집화는 ht_main이 알아서 통제하므로 FALSE
                            cluster_columns = FALSE,
                            width           = unit(0.5, "cm"),
                            show_row_names  = TRUE,  # 최종 대사물질 이름은 여기서 출력
                            row_names_gp    = gpar(fontsize = 10),
                            # -log10(P) 레전드 수평 설정
                            heatmap_legend_param = list(
                              title            = "-log10(p)",
                              title_position   = "topcenter",
                              legend_direction = "horizontal"),
                            cell_fun = function(j, i, x, y, w, h, fill) {
                              if (!is.na(fill)) {
                                grid.rect(x, y, w, h, gp = gpar(fill = fill, col = "grey60", lwd = 0.4))
                              } else {
                                grid.rect(x, y, w, h, gp = gpar(fill = "white", col = "grey60", lwd = 0.4))
                              }
                              if (!is.na(sig_before_text[i, j]) && sig_before_text[i, j] != "") {
                                grid.text(sig_before_text[i, j], x = x, y = y, 
                                          gp = gpar(fontsize = 10, fontface = "bold", col = "black"))
                              }
                            }); hmap_pval_before

draw(hmap_main_before + hmap_pval_before,
     heatmap_legend_side  = "bottom",
     annotation_legend_side = "bottom",
     merge_legend         = TRUE,
     padding              = unit(c(3, 3, 5, 70), "mm"))

# 파일 저장
svg("Figure/02 Gene/03-1-ko-heatmap-before.svg", 
    width = 10, height = 6)
draw(hmap_main_before + hmap_pval_before,
     heatmap_legend_side = "bottom",
     annotation_legend_side = "bottom",
     merge_legend = TRUE,
     padding = unit(c(3, 3, 5, 70), "mm"))
dev.off()

# ---------- 3-2. Ongoing ----------
# Data frame 준비
# Wilcoxon p-value 0.01 이하인 KO만 추출
wilcoxon_ongoing_sig <- wilcoxon_ongoing %>% filter(Wilcoxon_p < 0.01)
wilcoxon_ongoing_ko <- wilcoxon_ongoing_sig %>% select(KO, Wilcoxon_p)

# 원본 데이터에서 significant KO 추출
ko_ongoing_hmap <- ko_total_ongoing %>% 
  select(SampleID, all_of(wilcoxon_ongoing_ko$KO)) %>% 
  column_to_rownames("SampleID")

# 스케일링
hmap_ongoing_ko <- t(scale(ko_ongoing_hmap))

# 샘플 정보
ongoing_sample_info <- ko_total_ongoing %>% 
  select(SampleID, TRG_score, TRG_1, Tstage) %>% 
  column_to_rownames("SampleID")

# 샘플 그룹 내 hierarchical clustering
col_order_ongoing_CR <- colnames(hmap_ongoing_ko)[ongoing_sample_info$TRG_1 == "pCR"][
  hclust(dist(t(hmap_ongoing_ko[, ongoing_sample_info$TRG_1 == "pCR"])))$order
]
col_order_ongoing_nonCR <- colnames(hmap_ongoing_ko)[ongoing_sample_info$TRG_1 == "non-pCR"][
  hclust(dist(t(hmap_ongoing_ko[, ongoing_sample_info$TRG_1 == "non-pCR"])))$order
]

# 최종 정렬 순서
final_order_ongoing <- c(col_order_ongoing_CR, col_order_ongoing_nonCR)

hmap_ongoing_final <- hmap_ongoing_ko[, final_order_ongoing]
ongoing_annotation_col <- ongoing_sample_info[final_order_ongoing, ]

# Annotation 색상
ann_colors <- list(TRG_1 = group_colors, Tstage = stage_colors, TRG_score = score_colors)

# Annotation 정보
ha_ongoing <- HeatmapAnnotation(df = ongoing_annotation_col,
                                col = ann_colors,
                                annotation_name_side = "left",
                                gp = gpar(col = "black", lwd = 0.3))

# 메인 히트맵 생성
col_fun_main <- colorRamp2(c(-2, 0, 2), c("#4575b4", "#F8F8F8", "#d73027"))

set.seed(123)
hmap_main_ongoing <- Heatmap(matrix = hmap_ongoing_final,
                             name = "z-score",
                             col = col_fun_main,
                             top_annotation           = ha_ongoing,
                             cluster_columns          = FALSE,
                             cluster_rows             = TRUE,
                             clustering_distance_rows = "manhattan",
                             clustering_method_rows   = "ward.D2",
                             show_column_names        = FALSE,
                             show_row_names           = TRUE,
                             row_names_gp             = gpar(fontsize = 10),
                             border                   = TRUE,
                             rect_gp                  = gpar(col = "black", lwd = 0.3),
                             # Z-score 레전드 수평 설정
                             heatmap_legend_param = list(
                               title            = "z-score",
                               title_position   = "topcenter",
                               legend_direction = "horizontal",
                               at               = c(-2, -1, 0, 1, 2),
                               labels           = c("-2", "-1", "0", "1", "2"))); hmap_main_ongoing

# P-value 데이터 전처리
pval_ongoing_df <- wilcoxon_ongoing_ko %>% 
  mutate(log10_p = -log10(Wilcoxon_p),
         sig_star = case_when(Wilcoxon_p < 0.001 ~ "**",
                              Wilcoxon_p < 0.005 ~ "*",
                              TRUE ~ "")) %>% 
  column_to_rownames("KO")

# P-value 행렬 생성
# hmap_main의 행렬과 pval_matrix의 행렬 순서가 일치하도록 설정
pval_ongoing_matrix <- matrix(pval_ongoing_df[rownames(hmap_ongoing_final), "log10_p"], ncol = 1, dimnames = list(rownames(hmap_ongoing_final), "-log10(p)"))
sig_ongoing_text <- matrix(pval_ongoing_df[rownames(hmap_ongoing_final), "sig_star"], ncol = 1, dimnames = list(rownames(hmap_ongoing_final), "-log10(p)"))

pval_range <- range(pval_ongoing_matrix, na.rm = T)
col_fun_pval <- colorRamp2(c(pval_range[1], mean(pval_range), pval_range[2]), c("white", "#92C5DE", "#2166AC"))

# P-value 타일 생성
# 자동정렬유도 포함 코드
hmap_pval_ongoing <- Heatmap(matrix          = pval_ongoing_matrix,
                             name            = "-log10(p)",
                             col             = col_fun_pval,
                             cluster_rows    = FALSE, # 군집화는 ht_main이 알아서 통제하므로 FALSE
                             cluster_columns = FALSE,
                             width           = unit(0.5, "cm"),
                             show_row_names  = TRUE,  # 최종 대사물질 이름은 여기서 출력
                             row_names_gp    = gpar(fontsize = 10),
                             # -log10(P) 레전드 수평 설정
                             heatmap_legend_param = list(
                               title            = "-log10(p)",
                               title_position   = "topcenter",
                               legend_direction = "horizontal"),
                             cell_fun = function(j, i, x, y, w, h, fill) {
                               if (!is.na(fill)) {
                                 grid.rect(x, y, w, h, gp = gpar(fill = fill, col = "grey60", lwd = 0.4))
                               } else {
                                 grid.rect(x, y, w, h, gp = gpar(fill = "white", col = "grey60", lwd = 0.4))
                               }
                               if (!is.na(sig_ongoing_text[i, j]) && sig_ongoing_text[i, j] != "") {
                                 grid.text(sig_ongoing_text[i, j], x = x, y = y, 
                                           gp = gpar(fontsize = 10, fontface = "bold", col = "black"))
                               }
                             }); hmap_pval_ongoing

draw(hmap_main_ongoing + hmap_pval_ongoing,
     heatmap_legend_side  = "bottom",
     annotation_legend_side = "bottom",
     merge_legend         = TRUE,
     padding              = unit(c(3, 3, 5, 80), "mm"))

# 파일 저장
svg("Figure/02 Gene/03-2-ko-heatmap-ongoing.svg", 
    width = 10, height = 6)
draw(hmap_main_ongoing + hmap_pval_ongoing,
     heatmap_legend_side = "bottom",
     annotation_legend_side = "bottom",
     merge_legend = TRUE,
     padding = unit(c(3, 3, 5, 80), "mm"))
dev.off()

# ==================== 4. Correlation ====================

# ---------- 4-1. Species/Before ----------
# Prevalence > 0.3 필터링
s_prev30 <- s %>% 
  filter(SampleID %in% mb$SampleID) %>% 
  pivot_longer(cols = -SampleID,
               names_to = "Species",
               values_to = "Abundance") %>% 
  group_by(Species) %>% 
  summarise(SampleCount = n_distinct(SampleID[Abundance > 0]),
            Prevalence = SampleCount / n_distinct(mb$SampleID),
            .groups = "drop") %>% 
  filter(Prevalence >= 0.3); s_prev30

# 데이터 프레임 생성
s_valid <- s %>% 
  column_to_rownames("SampleID") %>% 
  select(all_of(s_prev30$Species)) %>% 
  rownames_to_column("SampleID") %>% 
  filter(SampleID %in% mb$SampleID); dim(s_valid) # 26 * 293

# metabolite와 합친 matrix 생성
corr_s_before <- s_valid %>% 
  left_join(ko_total_before %>% select(-TRG_1, -Tstage, -TRG_score), by = "SampleID") %>% 
  column_to_rownames("SampleID") %>% 
  as.matrix(); corr_s_before[1:6, 1:6]

# Correlation 계산
spearman_s_before <- Hmisc::rcorr(corr_s_before, type = "spearman")

# 결과 파일 생성
ko_var <- colnames(ko_total_before[, -(1:4)]); ko_var
species_var <- colnames(s_valid[, -1]); species_var

corr_s_before <- spearman_s_before$r
p_s_before <- spearman_s_before$P

res_s_before <- expand.grid(KO = ko_var,
                            Species = species_var,
                            stringsAsFactors = FALSE) %>% 
  mutate(Corr = map2_dbl(KO, Species, \(p, f) corr_s_before[p, f]),
         Pval = map2_dbl(KO, Species, \(p, f) p_s_before[p, f])) %>% 
  arrange(Pval, desc(abs(Corr))); head(res_s_before, 10)
# 연구실 컴퓨터로 쓰기

# Long format으로 변환
s_long <- s %>% 
  filter(SampleID %in% mb$SampleID) %>% 
  pivot_longer(cols = -SampleID,
               names_to = "Species",
               values_to = "Abundance") %>% 
  group_by(Species) %>% 
  summarise(Abundance = sum(Abundance), .groups = "drop")

ko_before_long <- ko_total_before %>% 
  select(-TRG_1, -Tstage, -TRG_score) %>% 
  pivot_longer(cols = -SampleID,
               names_to = "KO",
               values_to = "Abundance") %>% 
  group_by(KO) %>% 
  summarise(Abundance = sum(Abundance), .groups = "drop")

excel_s_before <- res_s_before %>% 
  left_join(ko_before_prev %>% 
              select(KO, Prevalence) %>% 
              rename(KoPrev = Prevalence)) %>% 
  left_join(ko_before_long %>% 
              rename(KoAbund = Abundance)) %>% 
  left_join(s_prev30 %>% 
              select(Species, Prevalence) %>%
              rename(SpePrev = Prevalence)) %>% 
  left_join(s_long %>%
              rename(SpeAbund = Abundance)) %>%
  relocate(c(KoPrev, KoAbund), .after = KO) %>% 
  relocate(c(SpePrev, SpeAbund), .after = Species); excel_s_before

# write.csv(excel_s_before, file = "Data/260614 Spearman - ko n species (before).csv", row.names = FALSE)

# ---------- 4-2. Species/Ongoing ----------
# Prevalence > 0.3 필터링
s_prev30 <- s %>% 
  filter(SampleID %in% mo$SampleID) %>% 
  pivot_longer(cols = -SampleID,
               names_to = "Species",
               values_to = "Abundance") %>% 
  group_by(Species) %>% 
  summarise(SampleCount = n_distinct(SampleID[Abundance > 0]),
            Prevalence = SampleCount / n_distinct(mo$SampleID),
            .groups = "drop") %>% 
  filter(Prevalence >= 0.3); s_prev30

# 데이터 프레임 생성
s_valid <- s %>% 
  column_to_rownames("SampleID") %>% 
  select(all_of(s_prev30$Species)) %>% 
  rownames_to_column("SampleID") %>% 
  filter(SampleID %in% mo$SampleID); dim(s_valid) # 16 * 289

# metabolite와 합친 matrix 생성
corr_s_ongoing <- s_valid %>% 
  left_join(ko_total_ongoing %>% select(-TRG_1, -Tstage, -TRG_score), by = "SampleID") %>% 
  column_to_rownames("SampleID") %>% 
  as.matrix(); corr_s_ongoing[1:6, 1:6]

# Correlation 계산
spearman_s_ongoing <- Hmisc::rcorr(corr_s_ongoing, type = "spearman")

# 결과 파일 생성
ko_var <- colnames(ko_total_ongoing[, -(1:4)]); ko_var
species_var <- colnames(s_valid[, -1]); species_var

corr_s_ongoing <- spearman_s_ongoing$r
p_s_ongoing <- spearman_s_ongoing$P

res_s_ongoing <- expand.grid(KO = ko_var,
                             Species = species_var,
                             stringsAsFactors = FALSE) %>% 
  mutate(Corr = map2_dbl(KO, Species, \(p, f) corr_s_ongoing[p, f]),
         Pval = map2_dbl(KO, Species, \(p, f) p_s_ongoing[p, f])) %>% 
  arrange(Pval, desc(abs(Corr))); head(res_s_ongoing, 10)
# 연구실 컴퓨터로 정리하기

# Long format으로 변환
s_long <- s %>% 
  filter(SampleID %in% mo$SampleID) %>% 
  pivot_longer(cols = -SampleID,
               names_to = "Species",
               values_to = "Abundance") %>% 
  group_by(Species) %>% 
  summarise(Abundance = sum(Abundance), .groups = "drop")

ko_ongoing_long <- ko_total_ongoing %>% 
  select(-TRG_1, -Tstage, -TRG_score) %>% 
  pivot_longer(cols = -SampleID,
               names_to = "KO",
               values_to = "Abundance") %>% 
  group_by(KO) %>% 
  summarise(Abundance = sum(Abundance), .groups = "drop")

excel_s_ongoing <- res_s_ongoing %>% 
  left_join(ko_ongoing_prev %>% 
              select(KO, Prevalence) %>% 
              rename(KoPrev = Prevalence)) %>% 
  left_join(ko_ongoing_long %>% 
              rename(KoAbund = Abundance)) %>% 
  left_join(s_prev30 %>% 
              select(Species, Prevalence) %>%
              rename(SpePrev = Prevalence)) %>% 
  left_join(s_long %>%
              rename(SpeAbund = Abundance)) %>%
  relocate(c(KoPrev, KoAbund), .after = KO) %>% 
  relocate(c(SpePrev, SpeAbund), .after = Species); excel_s_ongoing

# write.csv(excel_s_ongoing, file = "Data/260614 Spearman - ko n species (ongoing).csv", row.names = FALSE)

# ---------- 4-3. Species/Paired ----------
# Prevalence > 0.3 필터링
s_prev30 <- s %>% 
  filter(SampleID %in% mp$SampleID) %>% 
  pivot_longer(cols = -SampleID,
               names_to = "Species",
               values_to = "Abundance") %>% 
  group_by(Species) %>% 
  summarise(SampleCount = n_distinct(SampleID[Abundance > 0]),
            Prevalence = SampleCount / n_distinct(mp$SampleID),
            .groups = "drop") %>% 
  filter(Prevalence >= 0.3); s_prev30

# 데이터 프레임 생성
s_valid <- s %>% 
  column_to_rownames("SampleID") %>% 
  select(all_of(s_prev30$Species)) %>% 
  rownames_to_column("SampleID") %>% 
  filter(SampleID %in% mp$SampleID); dim(s_valid) # 32 * 278

s_paired_before <- s_valid %>% 
  filter(SampleID %in% ko_paired_before$SampleID)

s_paired_ongoing <- s_valid %>% 
  filter(SampleID %in% ko_paired_ongoing$SampleID)

s_paired_before_long <- s_paired_before %>% 
  pivot_longer(cols = -SampleID,
               names_to = "Species",
               values_to = "Abundance") %>% 
  group_by(Species) %>% 
  summarise(Abundance = sum(Abundance), .groups = "drop")

s_paired_ongoing_long <- s_paired_ongoing %>% 
  pivot_longer(cols = -SampleID,
               names_to = "Species",
               values_to = "Abundance") %>% 
  group_by(Species) %>% 
  summarise(Abundance = sum(Abundance), .groups = "drop")

# metabolite와 합친 matrix 생성
corr_s_paired_before <- s_paired_before %>% 
  left_join(ko_paired_before %>% select(-SNU_ID, -TRG_1, -Tstage, -TRG_score), by = "SampleID") %>% 
  column_to_rownames("SampleID") %>% 
  as.matrix(); corr_s_paired_before[1:6, 1:6]

corr_s_paired_ongoing <- s_paired_ongoing %>% 
  left_join(ko_paired_ongoing %>% select(-SNU_ID, -TRG_1, -Tstage, -TRG_score), by = "SampleID") %>% 
  column_to_rownames("SampleID") %>% 
  as.matrix(); corr_s_paired_ongoing[1:6, 1:6]

# Correlation 계산
spearman_s_paired_before <- Hmisc::rcorr(corr_s_paired_before, type = "spearman")
spearman_s_paired_ongoing <- Hmisc::rcorr(corr_s_paired_ongoing, type = "spearman")

# 결과 파일 생성
ko_var <- colnames(ko_paired_before[, -(1:5)]); ko_var
species_var <- colnames(s_valid[, -1]); species_var

corr_s_paired_before <- spearman_s_paired_before$r
p_s_paired_before <- spearman_s_paired_before$P

res_s_paired_before <- expand.grid(KO = ko_var,
                                   Species = species_var,
                                   stringsAsFactors = FALSE) %>% 
  mutate(Corr = map2_dbl(KO, Species, \(p, f) corr_s_paired_before[p, f]),
         Pval = map2_dbl(KO, Species, \(p, f) p_s_paired_before[p, f])) %>% 
  arrange(Pval, desc(abs(Corr))); head(res_s_paired_before, 10)
# 연구실 컴퓨터로 정리

ko_var <- colnames(ko_paired_ongoing[, -(1:5)]); ko_var
species_var <- colnames(s_valid[, -1]); species_var

corr_s_paired_ongoing <- spearman_s_paired_ongoing$r
p_s_paired_ongoing <- spearman_s_paired_ongoing$P

res_s_paired_ongoing <- expand.grid(KO = ko_var,
                                    Species = species_var,
                                    stringsAsFactors = FALSE) %>% 
  mutate(Corr = map2_dbl(KO, Species, \(p, f) corr_s_paired_ongoing[p, f]),
         Pval = map2_dbl(KO, Species, \(p, f) p_s_paired_ongoing[p, f])) %>% 
  arrange(Pval, desc(abs(Corr))); head(res_s_paired_ongoing, 10)
# 연구실 컴퓨터로 정리

# Long format으로 변환
ko_paired_before_long <- ko_paired_before %>% 
  select(-SNU_ID, -TRG_1, -Tstage, -TRG_score) %>% 
  pivot_longer(cols = -SampleID,
               names_to = "KO",
               values_to = "Abundance") %>% 
  group_by(KO) %>% 
  summarise(Abundance = sum(Abundance), .groups = "drop")

ko_paired_ongoing_long <- ko_paired_ongoing %>% 
  select(-SNU_ID, -TRG_1, -Tstage, -TRG_score) %>% 
  pivot_longer(cols = -SampleID,
               names_to = "KO",
               values_to = "Abundance") %>% 
  group_by(KO) %>% 
  summarise(Abundance = sum(Abundance), .groups = "drop")

excel_s_paired <- res_s_paired_before %>% 
  mutate(Name = paste0(KO, Species, sep = "|")) %>% 
  rename(b_Corr = Corr,
         b_Pval = Pval) %>% 
  full_join(res_s_paired_ongoing %>% 
              mutate(Name = paste0(KO, Species, sep = "|")) %>% 
              select(Name, Corr, Pval) %>% 
              rename(o_Corr = Corr,
                     o_Pval = Pval),
            by = "Name") %>% 
  select(-Name) %>% 
  left_join(ko_paired_before_long %>% 
              rename(b_KoAbund = Abundance),
            by = "KO") %>% 
  left_join(ko_paired_ongoing_long %>% 
              rename(o_KoAbund = Abundance),
            by = "KO") %>% 
  left_join(s_paired_before_long %>% 
              rename(b_SpeAbund = Abundance),
            by = "Species") %>% 
  left_join(s_paired_ongoing_long %>% 
              rename(o_SpeAbund = Abundance),
            by = "Species") %>% 
  select(KO, b_KoAbund, o_KoAbund,
         Species, b_SpeAbund, o_SpeAbund,
         b_Corr, o_Corr, b_Pval, o_Pval); excel_s_paired

# write.csv(excel_s_paired, file = "Data/260614 Spearman - ko n species (paired).csv", row.names = FALSE)

# ==================== 4. Group Annotation ====================

# ---------- 4-1. Volcano 0.1 ----------
wilcoxon_before_group <- wilcoxon_before %>% 
  filter(Wilcoxon_p <= 0.1) %>% 
  mutate(KO_ID = str_extract(KO, "^K\\d{5}"),
         Group = case_when(
           # 1. Glycan & fiber metabolism
           KO_ID %in% c("K01200", "K01207", "K01195", "K01854", "K02760", "K12111", "K19507", "K19509", "K17331", "K02082") ~ "Glycan & fiber metabolism",
           # 2. Amino acid & polyamine metabolism
           KO_ID %in% c("K00133", "K01714", "K01940", "K01873", "K09759", "K00135", "K01754", "K01629", "K01625", "K00797",
                        "K13747", "K02052", "K16651", "K15372", "K03736", "K01270", "K11206", "K10007") ~ "Amino acid & polyamine metabolism",
           # 3. Lipid & membrane metabolism
           KO_ID %in% c("K02371", "K01575", "K00634", "K18369", "K07192", "K13829", "K01735") ~ "Lipid & membrane metabolism",
           # 4. Energy & redox metabolism
           KO_ID %in% c("K03878", "K03879", "K03880", "K02261", "K02262", "K02125", "K03612", "K00197", "K04070", "K00956",
                        "K01571", "K08234", "K01069", "K13527") ~ "Energy & redox metabolism",
           # 5. Cofactor & vitamin biosynthesis
           KO_ID %in% c("K05934", "K02224", "K13542", "K11753", "K00796", "K01495", "K03742", "K00969", "K09457", "K03636",
                        "K00762", "K01591", "K01937") ~ "Cofactor & vitamin biosynthesis",
           # 6. Transport & secretion
           KO_ID %in% c("K10440", "K10542", "K15772", "K17318", "K18889", "K13889", "K09774", "K02077", "K06213", "K03089",
                        "K13280") ~ "Transport & secretion",
           # 7. Cell wall & structural
           KO_ID %in% c("K05365", "K01449", "K07260", "K08303", "K04773") ~ "Cell wall & structural",
           # 8. Xenobiotic & antibiotic response
           KO_ID %in% c("K20488", "K20490", "K20491") ~ "Xenobiotic & antibiotic response",
           # 9. Signaling & regulation
           KO_ID %in% c("K07658", "K07636", "K03415", "K07315", "K03563", "K06283", "K03481", "K07729", "K07741", "K03711",
                        "K00951", "K01524") ~ "Signaling & regulation",
           # 10. DNA/RNA processing
           KO_ID %in% c("K02341", "K02346", "K03763", "K03555", "K07459", "K12573", "K03727", "K03628", "K00554", "K02687",
                        "K09759", "K01873") ~ "DNA/RNA processing",
           # 11. Motility & colonization
           KO_ID %in% c("K02400", "K02401", "K02406", "K02407", "K02411", "K02412", "K02417", "K02422", "K02662", "K02669",
                        "K02236", "K02237", "K12510", "K07348", "K03415") ~ "Motility & colonization",
           # 12. Sporulation
           KO_ID %in% c("K06385", "K06392", "K06403", "K06405", "K06406", "K06412", "K03610", "K06518", "K06919") ~ "Sporulation",
           # Others (uncharacterized / hypothetical)
           TRUE ~ "Others")); wilcoxon_before_group

count_before_group <- wilcoxon_before_group %>% 
  mutate(Direction = factor(ifelse(Log2FC > 0, "pCR", "non-pCR"),
                            levels = c("pCR", "non-pCR"))) %>% 
  count(Group, Direction, name = "n") %>% 
  group_by(Group) %>% 
  mutate(total = sum(n)) %>% 
  ungroup() %>% 
  mutate(dot_id = map(n, ~seq_len(.x))) %>% 
  unnest(dot_id) %>% 
  mutate(x = ifelse(Direction == "pCR", dot_id, -dot_id)) %>% 
  filter(total >= 5); count_before_group

valid_ko_group <- count_before_group %>% 
  filter(Group != "Others") %>% 
  select(Group, Direction, n) %>% 
  group_by(Direction) %>% 
  distinct(Group, .keep_all = TRUE) %>% 
  pivot_wider(names_from = Direction,
              values_from = n,
              values_fill = 0) %>% 
  arrange(desc(pCR), `non-pCR`) %>% 
  pull(Group); valid_ko_group

volcano_before_group <- wilcoxon_before %>% 
  left_join(wilcoxon_before_group %>% select(KO, Group), by = "KO") %>% 
  mutate(Group = case_when(is.na(Group) ~ "Low p-value",
                           TRUE ~ Group)) %>% 
  filter(!is.na(Wilcoxon_p),
         Group %in% c(valid_ko_group, "Low p-value")); volcano_before_group

p_volcano_ko_group <- volcano_before_group %>% 
  mutate(Group = factor(Group, levels = c(valid_ko_group, "Low p-value", "Others"))) %>% 
  ggplot(aes(x = Log2FC, y = -log10(Wilcoxon_p))) +
  # geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = -log10(0.1), linetype = "dotted") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_point(data = ~ filter(.x, Group == "Low p-value"), color = "#CDCDCD", size = 3, alpha = 0.4) +
  geom_point(data = ~ filter(.x, Group == "Others"), aes(color = Group), size = 3) +
  geom_point(data = ~ filter(.x, !Group %in% c("Low p-value", "Others")), aes(color = Group), size = 3) +
  # geom_text_repel(aes(label = ID), size = rel(4)) +
  theme_classic() +
  scale_x_continuous(limits = c(-4.5, 4.5), expand = c(0, 0)) +
  scale_y_continuous(expand = c(0.01, 0.01)) +
  scale_color_manual(values = c("Amino acid & polyamine metabolism" = "#4E79A7",
                                "Motility & colonization"           = "#1B9E77",
                                "Transport & secretion"             = "#EDC948",
                                "Glycan & fiber metabolism"         = "#66C24A",
                                "Cofactor & vitamin biosynthesis"   = "#B07AA1",
                                "Signaling & regulation"            = "#76B7B2",
                                "Sporulation"                       = "#8C6D31",
                                "Energy & redox metabolism"         = "#F28E2B",
                                "DNA/RNA processing"                = "#6A3D9A",
                                "Lipid & membrane metabolism"       = "#E15759",
                                "Xenobiotic & antibiotic response"  = "#AF3B8F",
                                "Cell wall & structural"            = "#5C5C5C",
                                "Others"                            = "#BDBDBD"),
                     drop = FALSE) +
  theme(aspect.ratio = 1, 
        legend.position = "right") +
  labs(color = "Group", x = "Log2 Fold Change", y = "-Log10 P-value"); p_volcano_ko_group

p_count <- count_before_group %>% 
  filter(Group != "Others") %>% 
  mutate(Group = factor(Group, levels = rev(valid_ko_group))) %>% 
  ggplot(aes(x = x, y = Group, color = Group)) +
  geom_point(size = 3) +
  geom_vline(xintercept = 0, linetype = "dotted") +
  scale_color_manual(values = c("Amino acid & polyamine metabolism" = "#4E79A7",
                                "Motility & colonization"           = "#1B9E77",
                                "Transport & secretion"             = "#EDC948",
                                "Glycan & fiber metabolism"         = "#66C24A",
                                "Cofactor & vitamin biosynthesis"   = "#B07AA1",
                                "Signaling & regulation"            = "#76B7B2",
                                "Sporulation"                       = "#8C6D31",
                                "Energy & redox metabolism"         = "#F28E2B",
                                "DNA/RNA processing"                = "#6A3D9A",
                                "Lipid & membrane metabolism"       = "#E15759",
                                "Xenobiotic & antibiotic response"  = "#AF3B8F",
                                "Cell wall & structural"            = "#5C5C5C",
                                "Others"                            = "#BDBDBD")) +
  scale_x_continuous(limits = c(-12, 12)) +
  theme_classic() +
  theme(legend.position = "none",
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()) +
  labs(x = "KO count",
       y = NULL); p_count

p_volcano_count <- cowplot::plot_grid(p_volcano_ko_group,
                                      p_count, 
                                      ncol = 1,
                                      rel_heights = c(4, 1.5),
                                      align = "v")

ggsave("Figure/02 Gene/04-1-ko-volcano-group-0.1.svg", device = "svg",
       plot = p_volcano_count, width = 10, height = 9)

# ---------- 4-2. Volcano 0.05 ----------
wilcoxon_before_group <- wilcoxon_before %>% 
  filter(Wilcoxon_p <= 0.05) %>% 
  mutate(KO_ID = str_extract(KO, "^K\\d{5}"),
         Group = case_when(
           # 1. Glycan & fiber metabolism
           KO_ID %in% c("K01200", "K01207", "K01195", "K01854", "K02760", "K12111", "K19507", "K19509", "K17331", "K02082") ~ "Glycan & fiber metabolism",
           # 2. Amino acid & polyamine metabolism
           KO_ID %in% c("K00133", "K01714", "K01940", "K01873", "K09759", "K00135", "K01754", "K01629", "K01625", "K00797",
                        "K13747", "K02052", "K16651", "K15372", "K03736", "K01270", "K11206", "K10007") ~ "Amino acid & polyamine metabolism",
           # 3. Lipid & membrane metabolism
           KO_ID %in% c("K02371", "K01575", "K00634", "K18369", "K07192", "K13829", "K01735") ~ "Lipid & membrane metabolism",
           # 4. Energy & redox metabolism
           KO_ID %in% c("K03878", "K03879", "K03880", "K02261", "K02262", "K02125", "K03612", "K00197", "K04070", "K00956",
                        "K01571", "K08234", "K01069", "K13527") ~ "Energy & redox metabolism",
           # 5. Cofactor & vitamin biosynthesis
           KO_ID %in% c("K05934", "K02224", "K13542", "K11753", "K00796", "K01495", "K03742", "K00969", "K09457", "K03636",
                        "K00762", "K01591", "K01937") ~ "Cofactor & vitamin biosynthesis",
           # 6. Transport & secretion
           KO_ID %in% c("K10440", "K10542", "K15772", "K17318", "K18889", "K13889", "K09774", "K02077", "K06213", "K03089",
                        "K13280") ~ "Transport & secretion",
           # 7. Cell wall & structural
           KO_ID %in% c("K05365", "K01449", "K07260", "K08303", "K04773") ~ "Cell wall & structural",
           # 8. Xenobiotic & antibiotic response
           KO_ID %in% c("K20488", "K20490", "K20491") ~ "Xenobiotic & antibiotic response",
           # 9. Signaling & regulation
           KO_ID %in% c("K07658", "K07636", "K03415", "K07315", "K03563", "K06283", "K03481", "K07729", "K07741", "K03711",
                        "K00951", "K01524") ~ "Signaling & regulation",
           # 10. DNA/RNA processing
           KO_ID %in% c("K02341", "K02346", "K03763", "K03555", "K07459", "K12573", "K03727", "K03628", "K00554", "K02687",
                        "K09759", "K01873") ~ "DNA/RNA processing",
           # 11. Motility & colonization
           KO_ID %in% c("K02400", "K02401", "K02406", "K02407", "K02411", "K02412", "K02417", "K02422", "K02662", "K02669",
                        "K02236", "K02237", "K12510", "K07348", "K03415") ~ "Motility & colonization",
           # 12. Sporulation
           KO_ID %in% c("K06385", "K06392", "K06403", "K06405", "K06406", "K06412", "K03610", "K06518", "K06919") ~ "Sporulation",
           # Others (uncharacterized / hypothetical)
           TRUE ~ "Others")); wilcoxon_before_group

count_before_group <- wilcoxon_before_group %>% 
  mutate(Direction = factor(ifelse(Log2FC > 0, "pCR", "non-pCR"),
                            levels = c("pCR", "non-pCR"))) %>% 
  count(Group, Direction, name = "n") %>% 
  group_by(Group) %>% 
  mutate(total = sum(n)) %>% 
  ungroup() %>% 
  mutate(dot_id = map(n, ~seq_len(.x))) %>% 
  unnest(dot_id) %>% 
  mutate(x = ifelse(Direction == "pCR", dot_id, -dot_id)) %>% 
  filter(total >= 3); count_before_group

valid_ko_group <- count_before_group %>% 
  filter(Group != "Others") %>% 
  select(Group, Direction, n) %>% 
  group_by(Direction) %>% 
  distinct(Group, .keep_all = TRUE) %>% 
  pivot_wider(names_from = Direction,
              values_from = n,
              values_fill = 0) %>% 
  arrange(desc(pCR), `non-pCR`) %>% 
  pull(Group); valid_ko_group

volcano_before_group <- wilcoxon_before %>% 
  left_join(wilcoxon_before_group %>% select(KO, Group), by = "KO") %>% 
  mutate(Group = case_when(is.na(Group) ~ "Low p-value",
                           TRUE ~ Group)) %>% 
  filter(!is.na(Wilcoxon_p),
         Group %in% c(valid_ko_group, "Low p-value")); volcano_before_group

p_volcano_ko_group <- volcano_before_group %>% 
  mutate(Group = factor(Group, levels = c(valid_ko_group, "Low p-value", "Others"))) %>% 
  ggplot(aes(x = Log2FC, y = -log10(Wilcoxon_p))) +
  # geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_point(data = ~ filter(.x, Group == "Low p-value"), color = "#CDCDCD", size = 3, alpha = 0.4) +
  geom_point(data = ~ filter(.x, Group == "Others"), aes(color = Group), size = 3) +
  geom_point(data = ~ filter(.x, !Group %in% c("Low p-value", "Others")), aes(color = Group), size = 3) +
  # geom_text_repel(aes(label = ID), size = rel(4)) +
  theme_classic() +
  scale_x_continuous(limits = c(-4.5, 4.5), expand = c(0, 0)) +
  scale_y_continuous(expand = c(0.01, 0.01)) +
  scale_color_manual(values = c("Amino acid & polyamine metabolism" = "#4E79A7",
                                "Motility & colonization"           = "#1B9E77",
                                "Transport & secretion"             = "#EDC948",
                                "Glycan & fiber metabolism"         = "#66C24A",
                                "Cofactor & vitamin biosynthesis"   = "#B07AA1",
                                "Signaling & regulation"            = "#76B7B2",
                                "Sporulation"                       = "#8C6D31",
                                "Energy & redox metabolism"         = "#F28E2B",
                                "DNA/RNA processing"                = "#6A3D9A",
                                "Lipid & membrane metabolism"       = "#E15759",
                                "Xenobiotic & antibiotic response"  = "#AF3B8F",
                                "Cell wall & structural"            = "#5C5C5C",
                                "Others"                            = "#BDBDBD"),
                     drop = FALSE) +
  theme(aspect.ratio = 1, 
        legend.position = "right") +
  labs(color = "Group", x = "Log2 Fold Change", y = "-Log10 P-value"); p_volcano_ko_group

p_count <- count_before_group %>% 
  filter(Group != "Others") %>% 
  mutate(Group = factor(Group, levels = rev(valid_ko_group))) %>% 
  ggplot(aes(x = x, y = Group, color = Group)) +
  geom_point(size = 3) +
  geom_vline(xintercept = 0, linetype = "dotted") +
  scale_color_manual(values = c("Amino acid & polyamine metabolism" = "#4E79A7",
                                "Motility & colonization"           = "#1B9E77",
                                "Transport & secretion"             = "#EDC948",
                                "Glycan & fiber metabolism"         = "#66C24A",
                                "Cofactor & vitamin biosynthesis"   = "#B07AA1",
                                "Signaling & regulation"            = "#76B7B2",
                                "Sporulation"                       = "#8C6D31",
                                "Energy & redox metabolism"         = "#F28E2B",
                                "DNA/RNA processing"                = "#6A3D9A",
                                "Lipid & membrane metabolism"       = "#E15759",
                                "Xenobiotic & antibiotic response"  = "#AF3B8F",
                                "Cell wall & structural"            = "#5C5C5C",
                                "Others"                            = "#BDBDBD")) +
  scale_x_continuous(limits = c(-12, 12)) +
  theme_classic() +
  theme(legend.position = "none",
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()) +
  labs(x = "KO count",
       y = NULL); p_count

cowplot::plot_grid(
  p_volcano_ko_group,
  p_count,
  ncol = 1,
  rel_heights = c(4, 1.5),
  align = "v")

p_volcano_count <- cowplot::plot_grid(p_volcano_ko_group,
                                      p_count, 
                                      ncol = 1,
                                      rel_heights = c(4, 1.5),
                                      align = "v")

ggsave("Figure/02 Gene/04-1-ko-volcano-group-0.05.svg", device = "svg",
       plot = p_volcano_count, width = 10, height = 9)

# ---------- 4-3. Category annotation ----------
writeLines(wilcoxon_before$KO, "Data/KO before prev_0.5 list.txt")
# write.csv(wilcoxon_before, "Data/KO_before_annotation.csv", row.names = FALSE)

### KEGG pathway annotation
# Input / cache files
input_file <- wilcoxon_before
cache_file <- "RData/00_KEGG-KO 260616.rds"

# Extract KO indentifier
norm_ko <- function(x) {str_extract(toupper(str_trim(as.character(x))), "K\\d{5}")}

# Flatten KEGG fields into a searchable string
flat <- function(x) {
  if (is.null(x) || length(x) == 0) return("")
  y <- unlist(x, use.names = TRUE)
  z <- unique(c(names(y), unname(y)))
  z <- z[!is.na(z) & nzchar(z)]
  paste(z, collapse = " | ")
}

# Case-insensitive regex matching
hit <- function(x, rx) {
  if (is.na(rx) || rx == "") return(rep(FALSE, length(x)))
  str_detect(ifelse(is.na(x), "", x), regex(rx, ignore_case = TRUE))
}

# KO pre-processing
ko_input <- input_file %>% 
  mutate(KO = norm_ko(KO)) %>% 
  filter(!is.na(KO))

kos <- unique(ko_input$KO)

# Load KEGG cache
cache <- if (file.exists(cache_file)) readRDS(cache_file) else tibble(KO = character())
if (!"KO" %in% names(cache)) {cache <- tibble(KO = character())}

to_fetch <- setdiff(kos, cache$KO)
new_meta <- tibble()

# Retrieve KEGG metadata
if (length(to_fetch) > 0) {
  batches <- split(to_fetch, ceiling(seq_along(to_fetch) / 10))
  raw <- list()
  
  for (b in batches) {
    ans <- tryCatch(keggGet(paste0("ko:", b)),
                    error = function(e) list())
    
    if (length(ans) == 0) {
      ans <- lapply(b, function(k) {
        tryCatch(keggGet(paste0("ko:", k))[[1]], error = function(e) NULL)
      })
      ans <- Filter(Negate(is.null), ans)
    }
    
    raw <- c(raw, ans)
    Sys.sleep(0.2)
  }
  
  if (length(raw) > 0) {
    new_meta <- bind_rows(lapply(raw, function(z) { 
      tibble(KO = str_extract(flat(z$ENTRY), "K\\d{5}"),
             name = flat(z$NAME),
             definition = flat(z$DEFINITION),
             pathway_text = flat(z$PATHWAY),
             module_text = flat(z$MODULE),
             brite_text = flat(z$BRITE),
             fetch_status = "ok")
    }))
  }
  
  missing <- setdiff(to_fetch, new_meta$KO)
  
  if (length(missing) > 0) {
    new_meta <- bind_rows(new_meta,
                          tibble(KO = missing,
                                 name = "",
                                 definition = "",
                                 pathway_text = "",
                                 module_text = "",
                                 brite_text = "",
                                 fetch_status = "not_found"))
  }
  
  cache <- bind_rows(cache, new_meta) %>% 
    distinct(KO, .keep_all = TRUE)
  
  saveRDS(cache, cache_file) 
}

# KEGG pathway 입력이 완료된 KO 파일
# scoring에 사용할 통합 검색 문자열 생성
meta <- cache %>% 
  filter(KO %in% kos) %>% 
  mutate(search_text = str_to_lower(paste(name, definition, pathway_text, module_text, brite_text, sep = "|")),
         primary_text = str_to_lower(paste(name, definition, sep = "|")),
         brite_category = str_to_lower(brite_text)) 

# Category 배정 규칙 생성
rules <- tribble(
  ~category, ~ko_rx, ~pathway_rx, ~brite_rx, ~brite_hier_rx, ~strong_rx, ~medium_rx, ~guard_rx, ~guard_penalty,
  
  # Antimicrobial peptide
  "Antimicrobial peptide",
  "K03558|K13409|K15654|K15655|K15656|K15661|K15662|K15663|K15664|K15665|K15666|K15667|K15668|K16093|K16094|K16095|K16096|K16097|K16098|K16099|K16100|K16101|K16102|K16103|K16104|K16105|K16106|K16107|K16108|K16109|K16110|K16111|K16112|K16113|K16114|K16115|K16116|K16117|K16118|K16122|K16123|K16124|K16125|K16126|K16428|K16429|K16430|K16432|K20482|K20483|K20484|K20485|K20486|K20487|K20488|K20489|K20490|K20491|K20492|K20493|K20494|K27612|K27613|K27614|K27615|K27616|K27618",
  "",
  "bacteriocin|lantibiotic|lanthipeptide|ripp|ribosomally synthesized peptide|antimicrobial peptide|nisin|lacticin|mutacin|plantaricin|sakacin|pediocin|enterocin|colicin|microcin",
  "",
  "bacteriocin|lantibiotic|lanthipeptide|ripp|ribosomally synthesized peptide|nisin|lacticin|mutacin|plantaricin|sakacin|pediocin|enterocin|colicin|microcin|salivaricin|thuricin|subtilin|bovicin|cytolysin|gallidermin|epidermin|mersacidin|bacteriocin immunity|immunity protein|bacteriocin exporter|lantibiotic immunity|lantibiotic transporter|antimicrobial peptide",
  "peptide antibiotic|antimicrobial peptide exporter|abc transporter.*bacteriocin|\\blan[a-z]\\b|\\bnis[a-z]\\b|\\bped[a-z]\\b|\\bent[a-z]\\b|\\balb[a-z]\\b|\\bcva[a-z]\\b|\\bmch[a-z]\\b|\\bsrf[a-z]\\b|\\bitu[a-z]\\b|\\bfen[a-z]\\b|\\bpps[a-z]\\b|\\bbac[a-z]\\b|\\bgrs[a-z]\\b|\\btyc[a-z]\\b|\\bsyr[a-z]\\b|\\bvio[a-z]\\b|\\bblm[a-z]\\b",
  "beta-lactamase|carbapenemase|tetracycline resistance|vancomycin resistance|multidrug resistance|xenobiotic degradation",
  6,
  
  # Virulence/Secretion systems
  "Virulence/Secretion systems",
  "K03219|K03220|K03221|K03222|K03223|K03224|K03225|K03226|K03227|K03228|K03229|K03230|K03231|K03232|K03233|K03234|K03235|K03236|K03237|K03238|K03239|K03240|K03241|K03242|K03243|K03244|K03245|K03246|K03247|K03248|K03249|K03250|K03251|K03252|K03253|K03254|K03255|K03256|K03257|K03258|K03259|K03260|K03261|K03262|K03263|K03264|K03265|K03266|K03267|K03268|K03269|K03270|K03271|K03272|K03273|K03274|K03275|K03276|K03277|K03278|K03279|K03280|K03281|K03282|K03283|K03284|K03285|K03286|K03287|K03288|K03289|K03290|K03291|K03292|K03293|K03294|K03295|K03296|K03297|K03298|K03299|K03300",
  "ko03070|ko03060|ko02044|secretion system|bacterial secretion system|type iii secretion system|type iv secretion system|type vi secretion system",
  "secretion system|type iii secretion|type iv secretion|type vi secretion|virulence factor|pathogenicity|toxin secretion",
  "",
  "type iii secretion system|type iv secretion system|type vi secretion system|virulence factor|pathogenicity island|toxin secretion|cytotoxin|hemolysin|leukotoxin|enterotoxin|exotoxin|invasion protein|effector protein|secreted effector|vgrg|hcp|dot/icm|virb|vird|tss[a-z]|esa[a-z]|ess[a-z]",
  "secretion|virulence|pathogenicity|toxin|adhesin|colonization factor|fimbrial adhesin|host interaction|effector|invasion",
  "flagell|chemotaxis|quorum sensing|biofilm|bacteriocin|lantibiotic|ribosome|dna replication|transcriptional regulator|abc transporter",
  6,
  
  # Quorum sensing/biofilm/colonization
  "Quorum sensing/biofilm/colonization",
  "K07714|K07715|K07716|K07717|K07718|K07719|K07720|K07721|K07722|K07723|K07724|K07725|K07726|K07727|K07728|K07729|K07730|K07731|K07732|K07733",
  "ko02024|quorum sensing|biofilm formation",
  "quorum sensing|autoinducer|biofilm formation|biofilm|cell-cell signaling|pheromone signaling|competence",
  "",
  "quorum sensing|autoinducer|autoinducer-2|ai-2|luxs|luxi|luxr|agr|comx|comq|comk|comr|phr|rap|pheromone|competence factor|biofilm formation|biofilm regulator|biofilm-associated protein|exopolysaccharide biosynthesis|capsular polysaccharide biosynthesis|colonization factor|colonization protein|host colonization",
  "biofilm|colonization|adhesion|cell aggregation|extracellular matrix|exopolysaccharide|capsule|surface polysaccharide|community behavior|cell-cell communication",
  "flagell|chemotaxis|pilus|fimbria|type iii secretion|type iv secretion|type vi secretion|virulence factor|toxin|sensor kinase|response regulator|transcriptional regulator|ribosome|dna replication",
  6,
  
  # Motility/adhesion
  "Motility/adhesion",
  "K02386|K02387|K02388|K02389|K02390|K02391|K02392|K02393|K02394|K02395|K02396|K02397|K02398|K02399|K02400|K02401|K02402|K02403|K02404|K02405|K02406|K02407|K02408|K02409|K02410|K02411|K02412|K02413|K02414|K02415|K02416|K02417|K03406|K03407|K03408|K03409|K03410|K03411|K03412|K03413|K03414|K03415",
  "ko02030|ko02040|bacterial chemotaxis|flagellar assembly",
  "bacterial motility|flagellum|chemotaxis|pilus|fimbria",
  "",
  "flagell|chemotaxis|\\bfli[a-z0-9]*\\b|\\bflg[a-z0-9]*\\b|\\bflh[a-z0-9]*\\b|\\bmot[ab]\\b|\\bche[awyzbrv]\\b|pilus|pili|\\bpil[a-z0-9]*\\b|fimbria|\\bfim[a-z0-9]*\\b|curli|twitching motility|swarming motility|gliding motility",
  "type iv pilus|surface motility|adhesion protein|adhesin",
  "quorum sensing|autoinducer|luxs|agr|comx|pheromone|virulence factor|toxin",
  4,
  
  # Xenobiotic metabolism/AMR
  "Xenobiotic metabolism/AMR",
  "K00537|K00540|K00541|K00561|K00699|K01467|K01999|K05797",
  "ko00361|ko00362|ko00621|ko00622|ko00623|ko00625|ko00626|ko00627|ko00642|ko00643|ko00930|ko00980|ko00982|ko01501|ko01502|ko01503|xenobiotics|drug metabolism|antimicrobial resistance|beta-lactam resistance|vancomycin resistance|benzoate degradation|toluene degradation|nitrotoluene degradation|chlorobenzene degradation|atrazine degradation|caprolactam degradation",
  "xenobiotic|drug metabolism(?!\\s*-\\s*other)|drug degradation|detoxification|antimicrobial resistance|antibiotic resistance|multidrug resistance|beta-lactam resistance|vancomycin resistance",
  "09111",
  "antibiotic resistance|antimicrobial resistance|multidrug resistance|multidrug|beta-lactamase|extended-spectrum beta-lactamase|carbapenemase|aminoglycoside transferase|aminoglycoside phosphotransferase|chloramphenicol acetyltransferase|tetracycline resistance|macrolide resistance|vancomycin resistance|bacitracin resistance|fosfomycin resistance|rifampicin resistance|efflux pump|multidrug efflux|drug exporter|drug transporter|acr[a-z]|mdt[a-z]|mex[a-z]|oqx[a-z]|emr[a-z]|mar[a-z]|drug metabolism(?!\\s*-\\s*other)|xenobiotic degradation|detoxification|benzoate degradation|toluene degradation|chlorobenzene|chloroalkane|nitrotoluene|atrazine|caprolactam|dioxin|glutathione transferase|hydroxyacylglutathione",
  "detoxification enzyme|drug exporter|efflux pump|multidrug transporter",
  "bacteriocin|lantibiotic|lanthipeptide|ripp|nisin|lacticin|mutacin|plantaricin|sakacin|pediocin|enterocin|colicin|microcin|salivaricin|thuricin|subtilin|bovicin|cytolysin|epidermin|mersacidin|butyrate|propionate|acetate|isobutyrate|isobutanoate|isovalerate|valerate|pentanoate|2-methylbutyrate|crotonyl-coa|3-hydroxybutyryl-coa|acetoacetyl-coa|butyryl-coa|propionyl-coa|acetate kinase|phosphate acetyltransferase|acetate coa-transferase|acetate-coa transferase|methylmalonyl-coa|arsenic resistance|mercury resistance|copper resistance|heavy metal resistance|\\bcop[a-z0-9]*\\b|\\bcue[a-z0-9]*\\b|\\bcus[a-z0-9]*\\b|\\bczc[a-z0-9]*\\b|\\bznt[a-z0-9]*\\b|\\bzit[a-z0-9]*\\b|\\bmnt[a-z0-9]*\\b|\\bfeo[a-z0-9]*\\b|\\bnik[a-z0-9]*\\b|\\bfur\\b|\\bzur\\b|\\bnikr\\b|\\bmntr\\b|\\bcuer\\b|\\barsr\\b|bacteriocin exporter|lantibiotic transporter|lantibiotic immunity|nis[a-z]|spa[a-z]|epi[a-z]|lan[a-z]",
  6,
  
  # Fiber fermentation and SCFA
  "Fiber fermentation and SCFA",
  "K00625|K00925|K01034|K00634|K13788|K15833|K15834|K15835|K15836|K15837|K15838|K18118|K18119|K18120|K00239|K00244|K00245|K00246|K00247|K01676|K01679|K01026",
  "ko00650|ko00640|butanoate metabolism|propanoate metabolism",
  "butanoate metabolism|propanoate metabolism|short-chain fatty acid|scfa|fiber fermentation|succinate pathway|acrylate pathway|proprionyl-coa pathway",
  "",
  "butyrate|butanoate|propionate|propanoate|acetate|isobutyrate|isobutanoate|isovalerate|valerate|pentanoate|2-methylbutyrate|acetate kinase|phosphate acetyltransferase|acetate coa-transferase|acetate-coa transferase|butyryl-coa|butyryl-coa dehydrogenase|butyryl-coa:acetate coa-transferase|rotonase|crotonyl-coa|3-hydroxybutyryl-coa|acetoacetyl-coa|propionyl-coa|methylmalonyl-coa|isobutyryl-coa|isovaleryl-coa|2-methylbutyryl-coa|succinate pathway|acrylate pathway|pyruvate formate lyase|formate acetyltransferase|propanediol pathway|succinate dehydrogenase|fumarate reductase|fumarate hydratase|succinyl-coa transferase|succinyl-coa synthetase",
  "short-chain fatty acid|scfa|bcfa|branched-chain fatty acid|fiber degradation|resistant starch|inulin|pectin|arabinoxylan|fermentation pathway|butyrate producer|propionate producer|acetate producer|isobutyrate producer|isovalerate producer|succinate-producing|fumarate-reducing",
  "bacteriocin|lantibiotic|lanthipeptide|ripp|beta-lactamase|carbapenemase|multidrug resistance|drug efflux|xenobiotic degradation|bile acid|bile salt|cholate|secondary bile acid|nicotinate|nicotinamide|choline|betaine|wood-ljungdahl|reductive acetyl-coa|carbon fixation|methanogenesis",
  6,
  
  # Energy-coupled ion transport
  "Energy-coupled ion transport",
  "K02108|K02109|K02110|K02111|K02112|K02113|K02114|K02115|K02116|K02117|K02118|K02119|K02120|K02121|K02122|K02123|K02124|K02125|K02126|K02127|K02128|K02129|K02130|K02131|K02132|K02133|K02134|K02135|K02136|K02137|K02138|K02139|K02140|K02141|K02142|K02143|K02144|K02145|K02146|K02147|K02148|K02149|K02150|K02151|K02152|K02153|K02154|K02155|K02156|K02157|K02158|K02159|K02160|K02161|K02162|K02163|K02164|K02165|K02166|K02167|K02168|K02169|K02170|K02171|K02172|K02173|K02174|K02175|K02176|K02177|K02178|K02179|K02180|K02181|K02182|K02183|K02184|K02185|K02186|K02187|K02188|K02189|K02190|K02191|K02192|K02193|K02194|K02195|K02196|K02197|K02198|K02199",
  "oxidative phosphorylation|atp synthase|proton transport|sodium transport|electron transport chain|respiratory chain",
  "oxidative phosphorylation|proton motive force|sodium motive force|atp synthase|electron transport chain|respiratory chain",
  "",
  "atp synthase|f-type h+-transporting atpase|v-type atpase|a-type atpase|proton-translocating|h+-transporting|na+-transporting|sodium-translocating|proton pump|ion pump|respiratory chain|nadh dehydrogenase|cytochrome oxidase|cytochrome reductase|ferredoxin:nad oxidoreductase|rnf complex|mrp antiporter|nqr complex|membrane bioenergetics",
  "electrochemical gradient|proton gradient|sodium gradient|energy conservation",
  "flagell|chemotaxis|pilus|fimbria|abc transporter|major facilitator superfamily|mfs transporter|drug exporter|multidrug transporter|metal transporter",
  5,
  
  # Ion and metal homeostasis
  "Ion and metal homeostasis",
  "K02006|K02007|K02008|K02009|K02010|K02011|K02012|K02013|K02014|K02015|K02016|K02017|K02018|K02019|K02020|K02021|K02022|K02023|K02024|K02025|K02026|K02027|K02029|K02030|K02031|K02032|K02033|K02034|K02035|K02036|K02037|K02038|K02039|K02040|K02041|K02042|K02043|K02044|K02045|K02046|K02047|K02048|K02049|K02050|K02051|K02052|K02053|K02054|K02055|K02056|K02057|K02058|K02059|K02060|K02061|K02062|K02063|K02064|K02065|K02066|K02067|K02068|K02069|K02070|K02071|K02072|K02073|K02074|K02075|K02076|K02077|K02078|K02079|K02080|K02081|K02082|K02083|K02084|K02085|K02086|K02087|K02088|K02089",
  "iron uptake|iron transport|copper homeostasis|zinc homeostasis|nickel transport|manganese transport|cobalt transport|metal resistance",
  "iron homeostasis|metal homeostasis|metal resistance|iron acquisition|siderophore|metal transport",
  "",
  "iron transporter|ferrous iron transporter|ferric iron transporter|feo[a-z]|fhu[a-z]|fec[a-z]|fep[a-z]|siderophore|heme uptake|heme transporter|copper transporter|cop[a-z]|cue[a-z]|cus[a-z]|zinc transporter|znu[a-z]|znt[a-z]|czc[a-z]|nickel transporter|nik[a-z]|cobalt transporter|cbi[a-z]|cob[a-z]|manganese transporter|mnt[a-z]|magnesium transporter|mgt[a-z]|cor[a-z]|arsenic resistance|ars[a-z]|mercury resistance|mer[a-z]|chromate transporter|metal efflux|metal detoxification",
  "metal acquisition|metal scavenging|metal starvation|metal sensor|metal-responsive regulator|fur regulator|zur regulator|nikr regulator",
  "atp synthase|proton motive force|sodium motive force|nadh dehydrogenase|cytochrome oxidase|electron transport chain|flagellum|chemotaxis|abc transporter.*sugar|pts system|drug efflux|multidrug transporter",
  5,
  
  # DNA replication/repair
  "DNA replication/repair",
  "K02313|K02314|K02315|K02316|K02317|K02335|K02336|K02337|K02338|K02339|K02340|K02341|K02342|K02343|K02344|K02345|K02346|K02347|K02348|K02349|K02350|K02351|K02352|K02353|K02354|K02355|K02356|K02357|K03111|K03166|K03502|K03553|K03554|K03555|K03556|K03557|K03629|K03630|K03631|K03632|K03633|K03634|K03635|K03636|K03637|K03638|K03639|K03640|K03641|K04483|K04484|K04485|K04486|K04487|K04488|K04489|K04490",
  "ko03030|ko03410|ko03420|ko03430|ko03440|ko03450|ko03460|ko03470|dna replication|base excision repair|nucleotide excision repair|mismatch repair|homologous recombination",
  "dna replication|dna repair|mismatch repair|homologous recombination|recombination repair|chromosome maintenance",
  "09181",
  "dna polymerase|dna helicase|dna ligase|primase|replication initiation|replication protein|dna replication factor|single-strand binding protein|ssb|dna gyrase|topoisomerase|rec[a-z]|ruv[a-z]|rad[a-z]|uvr[a-z]|mut[a-z]|nth|nei|xth|alk[a-z]|lexa|dna repair protein|repair endonuclease|excinuclease|recombinase|homologous recombination|double-strand break repair|dna damage response|chromosome partitioning|chromosome segregation|structural maintenance of chromosome|smc protein",
  "replication fork|dna integrity|genome maintenance|dna damage checkpoint|chromosome maintenance|dna proofreading",
  "ribosomal protein|translation initiation factor|translation elongation factor|aminoacyl-trna synthetase|trna modification|rrna methyltransferase|rna polymerase|sigma factor|transcriptional regulator|two-component system|sensor kinase|response regulator|folate biosynthesis|dihydropteroate|wood-ljungdahl|carbon fixation|methanogenesis",
  5,
  
  # Transcription/Translation/RNA processing
  "Transcription/Translation/RNA processing",
  "K01866|K01867|K01868|K01869|K01870|K01871|K01872|K01873|K01874|K01875|K01876|K01877|K01878|K01879|K01880|K01881|K01882|K01883|K01884|K01885|K01886|K01887|K01888|K01889|K01890|K01891|K01892|K01893|K01894|K01895|K01896|K01897|K01898|K01899|K01900|K01901|K01902|K01903|K01904|K01905|K01906|K01907|K01908|K01909|K01910|K01911|K01912|K01913|K01914|K01915|K01916|K01917|K01918|K01919|K01920|K01921|K01922|K01923|K01924|K01925|K01926|K01927|K01928|K01929|K01930|K01931|K01932|K01933|K01934|K01935|K01936|K01937|K01938|K01939|K01940|K01941|K01942|K01943|K01944|K01945|K01946|K01947|K01948|K01949|K01950|K01951|K01952|K01953|K01954|K01955|K01956|K01957|K01958|K01959|K01960|K01961|K01962|K01963|K01964|K01965|K01966|K01967|K01968|K01969|K01970|K01971|K01972|K01973|K01974|K01975|K01976|K01977|K01978|K01979|K01980|K01981|K01982|K01983|K01984|K01985|K01986|K01987|K01988|K01989|K01990|K01991|K01992|K01993|K01994|K01995|K01996|K01997|K01998|K01999|K00566",
  "ko03010|ko03008|ko00970|ko03013|ko03015|ko03016|ko03018|ko03020|ribosome|aminoacyl-trna biosynthesis|rna degradation|transfer rna biogenesis",
  "ribosome|translation|transcription|aminoacyl-trna|trna biogenesis|rrna processing|rna degradation|transfer rna biogenesis",
  "09182|03016",
  "ribosomal protein|translation initiation factor|translation elongation factor|translation release factor|elongation factor|aminoacyl-trna synthetase|trna synthetase|trna modification|trna thiolation|transfer rna biogenesis|trna methyltransferase|trna pseudouridine|rrna methyltransferase|ribosome biogenesis|rna helicase|ribonuclease|rnase|rna degradosome|tmrna|ssra|ribosome recycling factor|peptide chain release factor|rna processing|rna degradation|rna-binding protein|rna chaperone|rna polymerase|sigma factor|transcription factor|transcription elongation|transcription termination",
  "ribosomal subunit|small ribosomal subunit|large ribosomal subunit|messenger rna|mrna|rrna|trna maturation|transcript processing|transcriptional machinery",
  "dna polymerase|dna helicase|dna ligase|rec[a-z]|ruv[a-z]|uvr[a-z]|mut[a-z]|dna repair|chromosome partition|chromosome segregation|topoisomerase iv|flagellum|chemotaxis|transporter",
  5,
  
  # Signal transduction/regulation
  "Signal transduction/regulation",
  "K02482|K02483|K02484|K02485|K02486|K02487|K02488|K02489|K02490|K02491|K02492|K02493|K02494|K03407|K03408|K03409|K03410|K03411|K03412|K03413|K03414|K03415|K07636|K07637|K07638|K07639|K07640|K07641|K07642|K07643|K07644|K07645|K07646|K07647|K07648|K07649|K07650|K07651|K07652|K07653|K07654|K07655|K07656|K07657",
  "ko02020|two-component system|signal transduction",
  "two-component system|signal transduction|response regulator|sensor kinase|transcriptional regulator",
  "09183",
  "two-component system|response regulator|sensor histidine kinase|histidine kinase|sensor kinase|hybrid kinase|phosphorelay|signal transduction|transcriptional regulator|transcription regulator|dna-binding response regulator|luxr family|araC family|lysR family|gntr family|marR family|tetR family|padR family|deoR family|fur family|zur family|nikR|ompR family|narL family|phoP|phoB|rstA|arcA|cpxR|baeR|basR|cheY|cheB|cheA|sigma-54 activator|enhancer binding protein|cyclic-di-gmp|c-di-gmp|diguanylate cyclase|ggdef domain|eal domain|hd-gyp domain|serine threonine kinase|protein phosphatase|regulatory protein",
  "environmental sensing|stress response regulator|global regulator|regulatory network|signal relay|secondary messenger",
  "quorum sensing|autoinducer|luxI|agr|comX|competence pheromone|biofilm formation|adhesin|fimbria|pilus|flagellum|type iii secretion|type iv secretion|type vi secretion|virulence factor|toxin",
  5,
  
  # Cell envelope/structure/stress response
  "Cell envelope/structure/stress response",
  "K02563|K02564|K02565|K02566|K02567|K02568|K02569|K02570|K02571|K02572|K02573|K02574|K02575|K02576|K02577|K02578|K02579|K02580|K02581|K02582|K02583|K02584|K02585|K02586|K02587|K02588|K02589|K02590|K03544|K03545|K03546|K03547|K03548|K03549|K03550|K03551|K03552",
  "ko00550|ko00540|peptidoglycan biosynthesis|lipopolysaccharide biosynthesis|cell wall|cell envelope",
  "cell envelope|cell wall|peptidoglycan|lipopolysaccharide|capsule|stress response",
  "",
  "peptidoglycan|cell wall|cell envelope|lipopolysaccharide|lps biosynthesis|lipid a|outer membrane|inner membrane|membrane protein|membrane assembly|envelope biogenesis|capsule biosynthesis|capsular polysaccharide|surface polysaccharide|teichoic acid|lipoteichoic acid|murein|mur[a-z]|pbp|penicillin-binding protein|divisome|cell division protein|fts[a-z]|mre[a-z]|rod shape|shape determination|osmotic stress|general stress protein|stress response protein|heat shock protein|cold shock protein|chaperone|dnaj|dnak|groel|groes|hslu|hslv|clpp|clpx|degp|phage shock protein|psp[a-z]|envelope stress|sigma e",
  "cell morphology|envelope integrity|protein folding|membrane integrity|surface structure|stress adaptation",
  "iron transport|copper transport|zinc transport|nickel transport|arsenic resistance|mercury resistance|two-component system|response regulator|sensor kinase|quorum sensing|biofilm|flagellum|chemotaxis|type iii secretion|type iv secretion|type vi secretion",
  5,
  
  # Cofactor/vitamin
  "Cofactor/vitamin",
  "K00798|K00799|K00800|K00801|K00802|K00803|K00804|K00805|K00806|K00807|K00808|K00809|K00810|K00811|K00812|K00813|K00814|K00815|K00816|K00817|K00818|K00819|K00820|K00821|K00822|K00823|K00824|K00825|K00826|K00827|K00828|K00829|K00830|K00831|K00832|K00833|K00834|K00835|K00836|K00837",
  "ko00730|ko00740|ko00750|ko00760|ko00770|ko00780|ko00790|ko00830|ko00860|ko00870|ko00890|nicotinate and nicotinamide metabolism|vitamin metabolism|cofactor biosynthesis|porphyrin metabolism|folate biosynthesis",
  "cofactor biosynthesis|vitamin biosynthesis|vitamin metabolism|nicotinate metabolism|nicotinamide metabolism|porphyrin metabolism|heme biosynthesis|folate biosynthesis",
  "09108",
  "vitamin biosynthesis|vitamin metabolism|cofactor biosynthesis|coenzyme biosynthesis|thiamine biosynthesis|riboflavin biosynthesis|flavin biosynthesis|pantothenate biosynthesis|coenzyme a biosynthesis|biotin biosynthesis|folate biosynthesis|tetrahydrofolate|cobalamin biosynthesis|vitamin b12 biosynthesis|pyridoxal phosphate|vitamin b6 biosynthesis|nicotinate|nicotinamide|niacin|nad biosynthesis|nad salvage|nad salvage pathway|nad synthetase|nad kinase|nad metabolism|nadp metabolism|nicotinamidase|nicotinate phosphoribosyltransferase|\\bnad[a-e]\\b|\\bpnc[a-c]\\b|menaquinone biosynthesis|ubiquinone biosynthesis|quinone biosynthesis|heme biosynthesis|porphyrin biosynthesis|corrin ring|cob[a-z]|cbi[a-z]|hem[a-z]|thi[a-z]|bio[a-z]|rib[a-z]|fol[a-z]|pdx[a-z]|pan[a-z]|coa biosynthesis|molybdenum cofactor|moco biosynthesis|tungsten cofactor|dihydropteroate synthase|folp|gtp cyclohydrolase|gch1|fole|tetrahydrobiopterin",
  "vitamin salvage|coenzyme assembly|tetrapyrrole biosynthesis|cofactor maturation|prosthetic group|vitamin b complex|b vitamin",
  "nadh dehydrogenase|electron transport chain|respiratory chain|oxidative phosphorylation|atp synthase|glutathione transferase|drug detoxification|iron-sulfur cluster|iron transport|nickel transport|copper transport|zinc transport|succinate semialdehyde|succinic semialdehyde|semialdehyde dehydrogenase|gabD|gabT|gaba degradation|glucuronidase|glucuronate|glycosaminoglycan",
  5,
  
  # Nucleotide
  "Nucleotide",
  "K01488|K01489|K01490|K01491|K01492|K01493|K01494|K01495|K01496|K01497|K01498|K01499|K01500|K01501|K01502|K01503|K01504|K01505|K01506|K01507|K01508|K01509|K01510|K01511|K01512|K01513|K01514|K01515|K01516|K01517|K01518|K01519|K01520|K01521|K01522|K01523|K01524|K01525|K01526|K01527",
  "ko00230|ko00240|ko00232|ko00231|purine metabolism|pyrimidine metabolism|caffeine metabolism",
  "purine metabolism|pyrimidine metabolism|nucleotide metabolism|nucleoside metabolism",
  "09104",
  "purine metabolism|pyrimidine metabolism|nucleotide metabolism|nucleoside metabolism|purine biosynthesis|pyrimidine biosynthesis|de novo purine|de novo pyrimidine|purine salvage|pyrimidine salvage|adenine|adenosine|guanine|guanosine|xanthine|hypoxanthine|inosine|uracil|uridine|cytosine|cytidine|thymine|thymidine|orotate|orotidine|ump biosynthesis|cmp biosynthesis|amp biosynthesis|gmp biosynthesis|atp biosynthesis|gtp biosynthesis|ctp biosynthesis|utp biosynthesis|pur[a-z]|pyr[a-z]|gua[a-z]|upp[a-z]|udp[a-z]|deo[a-z]|add|adk|apt|hpt|hprt|xpt|gmk|ndk|nrd[a-z]|ribonucleotide reductase|nucleoside phosphorylase|nucleotidase|nucleotide kinase|nucleotide synthetase|phosphoribosyltransferase",
  "nucleotide salvage|nucleobase salvage|nucleoside transporter|rna precursor|dna precursor|ribonucleotide metabolism|deoxyribonucleotide metabolism",
  "dna polymerase|dna helicase|dna ligase|dna repair|mismatch repair|homologous recombination|nucleotide excision repair|base excision repair|rna polymerase|ribosomal protein|translation|aminoacyl-trna|cofactor biosynthesis|folate biosynthesis|tetrahydrofolate|tetrahydrobiopterin|gtp cyclohydrolase|cobalamin biosynthesis|glyoxalase|methylglyoxal",
  5,
  
  # Lipid
  "Lipid",
  "K00059|K00074|K00128|K00208|K00626|K00627|K00632|K00634|K00641|K00648|K00823|K01046|K01897|K02372|K03821|K03921|K09458|K10254|K11533|K13044|K14454|K14455|K14456|K14457|K14458|K14459|K14460|K14461|K14462|K14463|K14464|K14465|K14466|K14467|K14468|K14469|K14470|K14471|K14472|K14473",
  "ko00061|ko00062|ko00071|ko00561|ko00564|ko00565|ko00591|ko00592|ko01040|fatty acid biosynthesis|fatty acid degradation(?![ ]*\\|[ ]*tyrosine metabolism)|glycerolipid metabolism|glycerophospholipid metabolism|ether lipid metabolism|biosynthesis of unsaturated fatty acids",
  "fatty acid metabolism|lipid metabolism|glycerolipid metabolism|glycerophospholipid metabolism|phospholipid metabolism|ether lipid metabolism",
  "09103",
  "lipid metabolism|fatty acid metabolism|fatty acid biosynthesis|fatty acid degradation(?![ ]*\\|[ ]*tyrosine metabolism)|fatty acid beta-oxidation|beta oxidation|acyl-coa|fatty acyl|acyl carrier protein|\\bacp\\b|fab[a-z]|fad[a-z]|acc[a-z]|bai[a-z]|acyltransferase|phospholipid|glycerophospholipid|glycerolipid|cardiolipin|phosphatidylglycerol|phosphatidylethanolamine|phosphatidylcholine|phosphatidylserine|phosphatidic acid|lysophospholipid|diacylglycerol|triacylglycerol|monoacylglycerol|glycerol kinase|glycerol-3-phosphate|glycerol dehydrogenase|lipase|esterase|long-chain fatty acid|medium-chain fatty acid|unsaturated fatty acid|saturated fatty acid|oleate|linoleate|linolenate|arachidonate|cyclopropane fatty acid|membrane lipid|lipoprotein|lipid transport|lipid biosynthesis|fatty acid elongation|acetyl-coa carboxylase|malonyl-coa|enoyl-acp reductase|3-oxoacyl-acp synthase|3-hydroxyacyl-acp dehydratase|bile acid metabolism|bile acid|bile salt hydrolase|bile salt|bsh|choloylglycine hydrolase|cholate|deoxycholate|lithocholate|chenodeoxycholate|ursodeoxycholate|taurocholate|glycocholate|secondary bile acid|7-alpha-hydroxysteroid dehydrogenase|7-beta-hydroxysteroid dehydrogenase|hydroxysteroid dehydrogenase|bile acid inducible|choloylglycine hydrolase",
  "fatty acid elongation|membrane phospholipid|lipid remodeling|lipid transport protein|lipoprotein biosynthesis|membrane lipid homeostasis",
  "butyrate|propionate|acetate|isobutyrate|isobutanoate|isovalerate|valerate|pentanoate|2-methylbutyrate|crotonyl-coa|3-hydroxybutyryl-coa|acetoacetyl-coa|butyryl-coa|propionyl-coa|methylmalonyl-coa|acetate kinase|phosphate acetyltransferase|phosphotransacetylase|acetate coa-transferase|acetate-coa transferase|butyrate kinase|butanoate metabolism|propanoate metabolism|short-chain fatty acid|\\bscfa\\b|branched-chain fatty acid|\\bbcfa\\b|polyketide|polyketide synthase|nonribosomal peptide|nrps|lantibiotic|lanthipeptide|bacteriocin|microcin|colicin|antimicrobial peptide|lipopolysaccharide|lps biosynthesis|lipid a|peptidoglycan|murein|cell wall biosynthesis",
  5,
  
  # Amino acid
  "Amino acid",
  "",
  "ko00250|ko00260|ko00270|ko00280|ko00300|ko00330|ko00340|ko00350|ko00360|ko00400|ko00410|ko00430|ko00440|ko00450|ko00460|alanine metabolism|aspartate metabolism|glutamate metabolism|glycine metabolism|serine metabolism|threonine metabolism|cysteine metabolism|methionine metabolism|valine metabolism|leucine metabolism|isoleucine metabolism|arginine metabolism|proline metabolism|histidine metabolism|tyrosine metabolism|phenylalanine metabolism|tryptophan metabolism",
  "amino acid metabolism|amino acid biosynthesis|amino acid degradation|branched-chain amino acid",
  "09105|09106",
  "amino acid metabolism|amino acid biosynthesis|amino acid degradation|alanine metabolism|aspartate metabolism|glutamate metabolism|glycine metabolism|serine metabolism|threonine metabolism|cysteine metabolism|methionine metabolism|valine metabolism|leucine metabolism|isoleucine metabolism|branched-chain amino acid|bcaa metabolism|lysine metabolism|arginine metabolism|proline metabolism|histidine metabolism|tyrosine metabolism|phenylalanine metabolism|tryptophan metabolism|alanine|aspartate|glutamate|glutamine|glycine|serine|threonine|cysteine|methionine|valine|leucine|isoleucine|lysine|arginine|ornithine|citrulline|proline|histidine|tyrosine|phenylalanine|tryptophan|asparagine|aminotransferase|transaminase|amino acid permease|amino acid racemase|amino acid dehydrogenase|glutamate synthase|glutamine synthetase|glutamate dehydrogenase|branched-chain amino acid aminotransferase|branched-chain alpha-keto acid dehydrogenase|succinate semialdehyde|succinic semialdehyde|semialdehyde dehydrogenase|gabD|gabT|gaba degradation",
  "amino acid transporter|peptide transporter|oligopeptide transporter|dipeptide transporter|nitrogen metabolism|urea cycle|polyamine biosynthesis|aro[a-z]|his[a-z]|trp[a-z]|tyr[a-z]|phe[a-z]|arg[a-z]|car[a-z]|lys[a-z]|dap[a-z]|met[a-z]|thr[a-z]|ilv[a-z]|leu[a-z]|glt[a-z]|gln[a-z]|asn[a-z]|asp[a-z]|cys[a-z]|ser[a-z]|gly[a-z]",
  "aminoacyl-trna|trna synthetase|aminoacyl-trna synthetase|ribosome|translation|ribosomal protein|butyrate|propionate|acetate|isobutyrate|isobutanoate|isovalerate|valerate|pentanoate|2-methylbutyrate|crotonyl-coa|3-hydroxybutyryl-coa|acetoacetyl-coa|butyryl-coa|propionyl-coa|methylmalonyl-coa|dna replication|dna repair|rna processing|transcription|fatty acid metabolism|lipid metabolism|bile acid metabolism",
  5,
  
  # Carbohydrate/glycan
  "Carbohydrate/glycan",
  "",
  "ko00051|ko00052|ko00500|ko00520|ko00531|ko00532|ko00534|ko00511|ko00513|ko00515|ko00512|ko00604|galactose metabolism|fructose and mannose metabolism|starch and sucrose metabolism|amino sugar and nucleotide sugar metabolism|glycan degradation|n-glycan|o-glycan|glycosaminoglycan",
  "carbohydrate metabolism|glycan metabolism|glycan degradation|glycosyltransferase|glycoside hydrolase",
  "09101(?!.*(folate|one carbon|cofactor|vitamin))|09107",
  "carbohydrate metabolism|glycan metabolism|glycan degradation|glycan biosynthesis|polysaccharide degradation|oligosaccharide degradation|starch metabolism|sucrose metabolism|fructose metabolism|mannose metabolism|galactose metabolism|amino sugar metabolism|nucleotide sugar metabolism|glycosyltransferase|glycoside hydrolase|glycosidase|carbohydrate esterase|carbohydrate-binding module|cazy|starch|sucrose|fructan|inulin|xylan|arabinan|pectin|cellulose|hemicellulose|mucin|glycan|amylase|pullulanase|xylanase|arabinofuranosidase|arabinanase|galactosidase|glucosidase|mannosidase|fucosidase|rhamnosidase|cellulase|endoglucanase|beta-glucanase|pectinase|pectate lyase|chitinase|levanase|inulinase|trehalase|maltase|sucrase|lactase|glycogen synthase|glycogen phosphorylase|glycan utilization|glucuronidase|glucuronate|glucuronide|glycosaminoglycan degradation|glyoxalase|methylglyoxal",
  "sugar transporter|sugar kinase|sugar isomerase|sugar epimerase|oligosaccharide utilization|carbohydrate-active enzyme|polysaccharide utilization locus|\\bpul[a-z0-9]*\\b",
  "glycolysis|gluconeogenesis|pentose phosphate pathway|pyruvate metabolism|citrate cycle|tca cycle|oxidative phosphorylation|electron transport chain|respiratory chain|atp synthase|nadh dehydrogenase|butyrate|propionate|acetate|isobutyrate|isobutanoate|isovalerate|valerate|pentanoate|2-methylbutyrate|crotonyl-coa|3-hydroxybutyryl-coa|acetoacetyl-coa|butyryl-coa|propionyl-coa|methylmalonyl-coa|acetate kinase|phosphate acetyltransferase|phosphotransacetylase|acetate coa-transferase|acetate-coa transferase|butyrate kinase|butanoate metabolism|propanoate metabolism|short-chain fatty acid|\\bscfa\\b|branched-chain fatty acid|\\bbcfa\\b|fatty acid metabolism|lipid metabolism|bile acid|bile salt|polyketide|nrps|lantibiotic|bacteriocin",
  5,
  
  # Energy
  "Energy",
  "",
  "ko00010|ko00020|ko00030|ko00680|ko00720|glycolysis|gluconeogenesis|citrate cycle|tca cycle|pentose phosphate pathway|methane metabolism|other carbon fixation pathways|carbon metabolism",
  "energy metabolism|oxidative phosphorylation|electron transport chain|respiratory chain|atp synthesis",
  "09102",
  "energy metabolism|glycolysis|gluconeogenesis|embden-meyerhof|pentose phosphate pathway|pyruvate metabolism|citrate cycle|tca cycle|tricarboxylic acid cycle|oxidative phosphorylation|electron transport chain|respiratory chain|atp synthase|f-type atpase|v-type atpase|\batpase\b|nadh dehydrogenase|nadh:quinone oxidoreductase|nuo[a-z0-9]*|succinate dehydrogenase|sdh[a-z0-9]*|cytochrome|cytochrome oxidase|cytochrome bd|cytochrome bc1|quinol oxidase|terminal oxidase|ubiquinone|menaquinone|quinone|ferredoxin|ferredoxin oxidoreductase|\bhydrogenase\b|formate dehydrogenase|carbon monoxide dehydrogenase|aerobic respiration|anaerobic respiration|respiration|proton motive force|pmf|atp production|energy conservation|energy generation|wood-ljungdahl|reductive acetyl-coa pathway|acetyl-coa decarbonylase|codh|methanogenesis|carbon fixation|methane metabolism|other carbon fixation",
  "electron acceptor|electron donor|redox reaction|oxidoreductase|dehydrogenase|ferredoxin|quinone reduction|respiratory complex",
  "fatty acid metabolism|lipid metabolism|bile acid metabolism|amino acid metabolism|amino acid biosynthesis|amino acid degradation|glycan degradation|glycosyltransferase|glycoside hydrolase|butyrate|propionate|acetate|isobutyrate|isobutanoate|isovalerate|valerate|pentanoate|2-methylbutyrate|short-chain fatty acid|\\bscfa\\b|branched-chain fatty acid|\\bbcfa\\b|flagellum|chemotaxis|pilus|fimbria|dna replication|dna repair|transcription|translation|ribosome",
  5,
  
  # General transport
  "General transport",
  "",
  "ko02010|ko02020|ABC transporter|phosphotransferase system|PTS system",
  "ABC transporter|ATP-binding cassette transporter|ABC-type transporter|MFS transporter|Major facilitator superfamily|PTS system|phosphotransferase system|symporter|antiporter|uniporter",
  "",
  "sugar transporter|amino acid transporter|peptide transporter|oligopeptide transporter|dipeptide transporter|nucleoside transporter|vitamin transporter|cofactor transporter|phosphate transporter|sulfate transporter|nitrate transporter|nitrite transporter|ammonium transporter|urea transporter|aquaporin|drug efflux pump",
  "opp[a-z0-9]*|dpp[a-z0-9]*|liv[a-z0-9]*|pot[a-z0-9]*|ugp[a-z0-9]*|pst[a-z0-9]*|mal[a-z0-9]*|mgl[a-z0-9]*|ara[a-z0-9]*|rbs[a-z0-9]*",
  "multidrug resistance|multidrug efflux|efflux pump|beta-lactamase|carbapenemase|tetracycline resistance|vancomycin resistance|bacteriocin|lantibiotic|lanthipeptide|microcin|colicin|antimicrobial peptide|flagellum|chemotaxis|pilus|fimbria|quorum sensing|autoinducer|luxs|agr|comx|type i secretion|type ii secretion|type iii secretion|type iv secretion|type vi secretion|secretin|virulence factor|atp synthase|f-type atpase|v-type atpase|proton motive force|tonb|exbb|exbd|sodium transporter|na+ transporter|na+/h+ antiporter|h+/na+ antiporter|potassium transporter|kdp[a-z0-9]*|trk[a-z0-9]*|iron transporter|ferric uptake|ferrous iron|siderophore|zinc transporter|copper transporter|manganese transporter|nickel transporter|cobalt transporter|magnesium transporter|metal homeostasis",
  4)

# Score matrix
score_mat <- sapply(seq_len(nrow(rules)), function(i) {
  r <- rules[i, ]
  guard_hit <- hit(meta$search_text, r$guard_rx)
  score <-
   12 * hit(meta$KO,           r$ko_rx)           + # KO hit = 12
    8 * hit(meta$pathway_text, r$pathway_rx)      + # Pathway hit = 8
    7 * hit(meta$module_text,  r$pathway_rx)      + # Module hit = 7
    8 * hit(meta$brite_text,   r$brite_rx)        + # BRITE hit = 8
    4 * hit(meta$brite_category, r$brite_hier_rx) + # BRITE category hit = 4
    7 * hit(meta$primary_text, r$strong_rx)       + # name/definition strong hit = 7
    3 * hit(meta$search_text,  r$strong_rx)       + # 전체 metadata strong hit = 3
    1 * hit(meta$search_text,  r$medium_rx)
  
  score <- ifelse(guard_hit, pmax(score - r$guard_penalty, 0), score) # guard hit 시 penalty 적용
  score
})

colnames(score_mat) <- rules$category

# Top categories
ord <- t(apply(score_mat, 1, order, decreasing = TRUE))

top_idx <- ord[, 1]
second_idx <- ord[, 2]

top_score <- score_mat[cbind(seq_len(nrow(score_mat)), top_idx)]
second_score <- score_mat[cbind(seq_len(nrow(score_mat)), second_idx)]

top_category <- rules$category[top_idx]
second_category <- rules$category[second_idx]

margin <- top_score - second_score

# Candidate categories
format_candidates <- function(x, n = 5) {
  x <- sort(x[x > 0], decreasing = TRUE)
  if (!length(x)) return("")
  paste(paste0(names(x)[seq_len(min(n, length(x)))],
               "=",
               as.integer(x[seq_len(min(n, length(x)))])), 
        collapse = "; ")
}

candidate_categories <- apply(score_mat, 1, format_candidates)

# Evidence
get_evidence <- function(i) {
  r <- rules[top_idx[i], ]
  ev <- c(if (hit(meta$pathway_text[i], r$pathway_rx)) "PATHWAY",
          if (hit(meta$module_text[i],  r$pathway_rx)) "MODULE",
          if (hit(meta$brite_text[i],   r$brite_rx))   "BRITE",
          if (hit(meta$search_text[i],  r$strong_rx))  "STRONG_KEYWORD",
          if (hit(meta$search_text[i],  r$medium_rx))  "MEDIUM_KEYWORD",
          if (hit(meta$search_text[i],  r$guard_rx))   "GUARD")
  paste(ev, collapse = ";")
}

evidence_type <- vapply(seq_len(nrow(meta)),
                        get_evidence,
                        character(1))

# Unknown
unknown_rx <- paste(c("hypothetical protein",
                      "uncharacterized protein",
                      "unknown protein",
                      "protein of unknown function",
                      "domain of unknown function",
                      "\\bduf\\d*"), 
                    collapse = "|")

unknown_like <- hit(meta$search_text, unknown_rx)

# Classification thresholds
assign_min_score  <- 10
unknown_min_score <- 10
high_min_score    <- 24
medium_min_score  <- 14
clear_margin      <- 3

# Final assignment
auto <- meta %>%
  mutate(top_category = top_category,
         top_score = as.integer(top_score),
         
         second_category = second_category,
         second_score = as.integer(second_score),
         
         score_margin = as.integer(margin),
         
         assigned_category = case_when(fetch_status != "ok" ~ "Uncharacterized",
                                       top_score < assign_min_score ~ "Uncharacterized",
                                       unknown_like & top_score < unknown_min_score ~ "Uncharacterized",
                                       TRUE ~ top_category),
         
         confidence = case_when(assigned_category == "Uncharacterized" & fetch_status != "ok" ~ "none",
                                assigned_category == "Uncharacterized" ~ "low_or_none",
                                top_score >= high_min_score & score_margin >= clear_margin ~ "high",
                                top_score >= medium_min_score & score_margin >= clear_margin ~ "medium",
                                top_score >= high_min_score & second_score >= high_min_score ~ "duplicate_high",
                                top_score >= medium_min_score & second_score >= medium_min_score ~ "duplicate_med",
                                top_score >= assign_min_score ~ "ambiguous",
                                TRUE ~ "low"))

auto_expand <- bind_rows(auto %>% filter(!confidence %in% c("duplicate_high", "duplicate_med")),
                         auto %>% filter(confidence %in% c("duplicate_high", "duplicate_med")) %>% mutate(assigned_category = top_category),
                         auto %>% filter(confidence %in% c("duplicate_high", "duplicate_med")) %>% mutate(assigned_category = second_category))

# hist(auto_expand %>% pull(top_score), breaks = 20); table(auto_expand$top_score) 
# hist(auto_expand %>% pull(score_margin), breaks = 20); table(auto_expand$score_margin)
# high_min_score = 24; medium_min_score = 14; clear_margin = 3

# saveRDS(auto, file = "260616 KO_category_v1.RDS")

# Category order
upper_manhatten_order <- c("Ecological interaction", "Biomolecule metabolism", "Energy metabolism", "Information processing", "Cellular processes", "Uncharacterized")
assigned_ei <- c("Xenobiotic metabolism/AMR", "Antimicrobial peptide", "Motility/adhesion", "Quorum sensing/biofilm/colonization", "Virulence/Secretion systems")
assigned_bm <- c("Amino acid", "Carbohydrate/glycan", "Cofactor/vitamin", "Nucleotide", "Lipid")
assigned_em <- c("Energy", "Energy-coupled ion transport", "Fiber fermentation and SCFA")
assigned_ip <- c("Transcription/Translation/RNA processing", "DNA replication/repair")
assigned_cp <- c("Ion and metal homeostasis", "Cell envelope/structure/stress response", "Signal transduction/regulation", "General transport")

# KO category data
ko_category_unique <- auto_expand %>% 
  mutate(upper_category = factor(case_when(assigned_category %in% assigned_ei ~ "Ecological interaction",
                                           assigned_category %in% assigned_bm ~ "Biomolecule metabolism",
                                           assigned_category %in% assigned_em ~ "Energy metabolism",
                                           assigned_category %in% assigned_ip ~ "Information processing",
                                           assigned_category %in% assigned_cp ~ "Cellular processes",
                                           TRUE ~ "Uncharacterized"),
                                 levels = c(upper_manhatten_order))) %>% 
  select(KO, name, upper_category, assigned_category, confidence, top_category, top_score, second_category, second_score, score_margin, brite_category, primary_text, search_text) %>% 
  arrange(upper_category, assigned_category, KO); head(ko_category_unique)

# Wilcoxon file + KO category
wilcoxon_before_category <- ko_input %>% 
  left_join(ko_category_unique %>% select(KO, name, upper_category, assigned_category, top_category, confidence, brite_category, primary_text, search_text),
            by = "KO"); wilcoxon_before_category

ko_category_summary <- ko_category_unique %>% 
  filter(confidence %in% c("high", "medium", "duplicate_high", "duplicate_med")) %>% 
  count(upper_category, assigned_category, confidence, name = "confidence_total") %>% 
  group_by(upper_category, assigned_category) %>% 
  mutate(assigned_total = sum(confidence_total)) %>% 
  ungroup() %>% 
  group_by(upper_category) %>% 
  mutate(upper_total = sum(confidence_total)) %>% 
  ungroup() %>% 
  select(upper_category, upper_total, assigned_category, assigned_total, confidence, confidence_total) %>% 
  arrange(upper_category, desc(assigned_total), assigned_category) %>% 
  mutate(assigned_category = factor(assigned_category, levels = unique(assigned_category))); print(ko_category_summary, n = Inf)

table(wilcoxon_before_category$confidence)

# write.csv(ko_category_unique, "Data/260618 KO classification unique.csv", row.names = FALSE) # KO별 unique annotation 결과
# write.csv(wilcoxon_before_category, "Data/260618 KO classification unique wilcoxon.csv", row.names = FALSE) # Wilcoxon 포함 결과

# ---------- 4-4. Manhatten plot ----------
ko_manhattan_df <- wilcoxon_before_category %>% 
  filter(confidence %in% c("high", "duplicate_high", "medium", "duplicate_med")) %>% 
  droplevels() %>% 
  mutate(assigned_category = factor(assigned_category, levels = unique(ko_category_summary$assigned_category))) %>% 
  arrange(assigned_category, Wilcoxon_p) %>% 
  mutate(`-log10(p)` = -log10(Wilcoxon_p),
         index = row_number()); ko_manhattan_df # 2,870 * 11

# saveRDS(ko_manhattan_df, file = "260619 KO_category_v3.RDS")

ko_axis_df <- ko_manhattan_df %>%
  group_by(assigned_category) %>%
  summarise(start = min(index),
            end = max(index),
            center = mean(range(index)),
            .groups = "drop")

ko_boundary_pos <- ko_axis_df$end[-nrow(ko_axis_df)]

ko_category_n <- ko_manhattan_df %>%
  count(assigned_category, name = "total") %>%
  left_join(ko_manhattan_df %>% filter(Wilcoxon_p <= 0.05) %>% count(assigned_category, name = "sig"),
            by = "assigned_category") %>%
  mutate(sig = replace_na(sig, 0), label = paste0(sig, "/", total)) %>%
  left_join(ko_axis_df, by = "assigned_category"); ko_category_n

p_ko_manhattan <- ko_manhattan_df %>% 
  ggplot(aes(x = index, y = `-log10(p)`, color = upper_category)) +
  geom_point(size = 1.5, alpha = 0.9) +
  geom_hline(yintercept = -log10(0.05),
             linetype = "dashed",
             color = "black") +
  geom_vline(xintercept = ko_boundary_pos,
             color = "grey80",
             linewidth = 0.3) +
  scale_color_manual(values = c("Energy metabolism"      = "#F4C95D",
                                "Biomolecule metabolism" = "#E7A76C",
                                "Information processing" = "#7FB3E6",
                                "Cellular processes"     = "#B9A3E3",
                                "Ecological interaction" = "#7ABF8A"),
                     name = "Category") +
  geom_text(data = ko_category_n,
            aes(x = center, y = 3, label = label),
            inherit.aes = FALSE,
            size = 4.0) +
  scale_x_continuous(breaks = ko_axis_df$center,
                     labels = ko_axis_df$assigned_category,
                     expand = c(0.01, 0.01)) +
  labs(color = NULL, y = "-log10(p)", x = NULL) +
  theme_pubr() +
  theme(axis.text.x = element_text(size = rel(1.0), hjust = 0.5, vjust = 1),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_text(size = rel(1.2)),
        panel.border = element_rect(),
        legend.title = element_text(size = rel(1.0)),
        legend.text = element_text(size = rel(0.9)),
        legend.position = "top"); p_ko_manhattan

ggsave("Figure/02 Gene/04-2-ko-manhattan.svg",
       plot = p_ko_manhattan, width = 11, height = 2.5, device = "svg")

# ==================== 5. Heatmap ====================

# ---------- 5-1. Sample ----------
# KO ID file
ko_id_before <- ko_total_before
colnames(ko_id_before) <- c("SampleID", "TRG_1", "Tstage", "TRG_score",
                            str_extract(colnames(ko_id_before)[-c(1:4)], "K\\d{5}")); head(colnames(ko_id_before))

# Target strains
hmap_ko_group <- ko_manhattan_df %>% 
  filter(Wilcoxon_p < 0.05) %>% 
  pull(KO) %>% 
  sort(); hmap_ko_group

# 원본 데이터에서 significant KO 추출
ko_group_hmap <- ko_id_before %>% 
  select(SampleID, all_of(hmap_ko_group)) %>% 
  column_to_rownames("SampleID") %>% 
  t() %>% 
  as.data.frame() %>% 
  rownames_to_column("KO") %>% 
  left_join(ko_manhattan_df %>% select(KO, name) %>% distinct(), by = "KO") %>% 
  mutate(KO = paste0(KO, ": ", name)) %>% 
  select(-name) %>% 
  column_to_rownames("KO") %>% 
  t(); ko_group_hmap
colnames(ko_group_hmap) <- gsub("\\s*\\[EC:[^]]+\\]", "", colnames(ko_group_hmap))

# 스케일링
hmap_group_ko <- t(scale(ko_group_hmap))

# 샘플 정보
group_sample_info <- ko_id_before %>% 
  select(SampleID, TRG_score, TRG_1, Tstage) %>% 
  column_to_rownames("SampleID")

# 샘플 그룹 내 hierarchical clustering
col_order_group_CR <- colnames(hmap_group_ko)[group_sample_info$TRG_1 == "pCR"][
  hclust(dist(t(hmap_group_ko[, group_sample_info$TRG_1 == "pCR"])))$order
]
col_order_group_nonCR <- colnames(hmap_group_ko)[group_sample_info$TRG_1 == "non-pCR"][
  hclust(dist(t(hmap_group_ko[, group_sample_info$TRG_1 == "non-pCR"])))$order
]

# 최종 정렬 순서
final_order_group <- c(col_order_group_CR, col_order_group_nonCR)

hmap_group_final <- hmap_group_ko[, final_order_group]
group_annotation_col <- group_sample_info[final_order_group, ]

# Annotation 색상
ann_colors <- list(TRG_1 = group_colors, Tstage = stage_colors, TRG_score = score_colors)

# Annotation 정보
ha_group <- HeatmapAnnotation(df = group_annotation_col,
                              col = ann_colors,
                              annotation_name_side = "left",
                              gp = gpar(col = "black", lwd = 0.3))

# 메인 히트맵 생성
col_fun_main <- colorRamp2(c(-2, 0, 2), c("#4575b4", "#F8F8F8", "#d73027"))

set.seed(123)
hmap_main_group <- Heatmap(matrix = hmap_group_final,
                           name = "z-score",
                           col = col_fun_main,
                           top_annotation           = ha_group,
                           cluster_columns          = FALSE,
                           cluster_rows             = TRUE,
                           clustering_distance_rows = "manhattan",
                           clustering_method_rows   = "ward.D2",
                           show_column_names        = FALSE,
                           show_row_names           = TRUE,
                           row_names_gp             = gpar(fontsize = 10),
                           border                   = TRUE,
                           rect_gp                  = gpar(col = "black", lwd = 0.3),
                           # Z-score 레전드 수평 설정
                           heatmap_legend_param = list(
                              title            = "z-score",
                              title_position   = "topcenter",
                              legend_direction = "horizontal",
                              at               = c(-2, -1, 0, 1, 2),
                              labels           = c("-2", "-1", "0", "1", "2"))); hmap_main_group

# P-value 데이터 전처리
pval_group_df <- wilcoxon_before_category %>% 
  filter(confidence %in% c("high", "medium") |
           (confidence %in% c("duplicate_high", "duplicate_med") &
              top_category == assigned_category)) %>% 
  mutate(KO = paste0(KO, ": ", name),
         KO = gsub("\\s*\\[EC:[^]]+\\]", "", KO)) %>% 
  select(KO, Wilcoxon_p, Log2FC, CR_mean, nonCR_mean, upper_category) %>% 
  mutate(log10_p = -log10(Wilcoxon_p),
         sig_star = case_when(Wilcoxon_p < 0.005 ~ "***",
                              Wilcoxon_p < 0.01 ~ "**",
                              TRUE ~ "")) %>% 
  column_to_rownames("KO"); pval_group_df

pval_group_csv <- pval_group_df %>% 
  rownames_to_column("KO"); pval_group_csv

# write.csv(pval_group_csv, "Data/260624 KO p-value filtering (0.05).csv", row.names = FALSE)

# P-value 행렬 생성
# hmap_main의 행렬과 pval_matrix의 행렬 순서가 일치하도록 설정
pval_group_matrix <- matrix(pval_group_df[rownames(hmap_group_final), "log10_p"], ncol = 1, dimnames = list(rownames(hmap_group_final), "-log10(p)"))
sig_group_text <- matrix(pval_group_df[rownames(hmap_group_final), "sig_star"], ncol = 1, dimnames = list(rownames(hmap_group_final), "-log10(p)"))

pval_range <- range(pval_group_matrix, na.rm = T)
col_fun_pval <- colorRamp2(c(pval_range[1], mean(pval_range), pval_range[2]), c("white", "#92C5DE", "#2166AC"))

# P-value 타일 생성
# 자동정렬유도 포함 코드
hmap_pval_group <- Heatmap(matrix          = pval_group_matrix,
                            name            = "-log10(p)",
                            col             = col_fun_pval,
                            cluster_rows    = FALSE, # 군집화는 ht_main이 알아서 통제하므로 FALSE
                            cluster_columns = FALSE,
                            width           = unit(0.5, "cm"),
                            show_row_names  = TRUE,  # 최종 대사물질 이름은 여기서 출력
                            row_names_gp    = gpar(fontsize = 10),
                            # -log10(P) 레전드 수평 설정
                            heatmap_legend_param = list(
                              title            = "-log10(p)",
                              title_position   = "topcenter",
                              legend_direction = "horizontal"),
                            cell_fun = function(j, i, x, y, w, h, fill) {
                              if (!is.na(fill)) {
                                grid.rect(x, y, w, h, gp = gpar(fill = fill, col = "grey60", lwd = 0.4))
                              } else {
                                grid.rect(x, y, w, h, gp = gpar(fill = "white", col = "grey60", lwd = 0.4))
                              }
                              if (!is.na(sig_group_text[i, j]) && sig_group_text[i, j] != "") {
                                grid.text(sig_group_text[i, j], x = x, y = y, 
                                          gp = gpar(fontsize = 10, fontface = "bold", col = "white"))
                              }
                            }); hmap_pval_group

# Log2FC 행렬 생성
# hmap_main의 행렬과 pval_matrix의 행렬 순서가 일치하도록 설정
lfc_group_matrix <- matrix(pval_group_df[rownames(hmap_group_final), "Log2FC"], ncol = 1, dimnames = list(rownames(hmap_group_final), "Log2FC"))

lfc_range <- range(lfc_group_matrix, na.rm = T)
col_lfc_pval <- colorRamp2(c(lfc_range[1], 0, lfc_range[2]), c("#DE7872", "white", "#4FAE9A"))

hmap_lfs_group <- Heatmap(matrix          = lfc_group_matrix,
                          name            = "Log2FC",
                          col             = col_lfc_pval,
                          cluster_rows    = FALSE, # 군집화는 ht_main이 알아서 통제하므로 FALSE
                          cluster_columns = FALSE,
                          width           = unit(0.5, "cm"),
                          show_row_names  = TRUE,  # 최종 대사물질 이름은 여기서 출력
                          row_names_gp    = gpar(fontsize = 10),
                          # -log10(P) 레전드 수평 설정
                          heatmap_legend_param = list(
                            title            = "Log2FC",
                            title_position   = "topcenter",
                            legend_direction = "horizontal"),
                          cell_fun = function(j, i, x, y, w, h, fill) {
                            if (!is.na(fill)) {
                              grid.rect(x, y, w, h, gp = gpar(fill = fill, col = "grey60", lwd = 0.4))
                            } else {
                              grid.rect(x, y, w, h, gp = gpar(fill = "white", col = "grey60", lwd = 0.4))
                            }
                          }); hmap_lfs_group

# 그룹별 풍부도 행렬 생성
# hmap_main의 행렬과 pval_matrix의 행렬 순서가 일치하도록 설정
# CR group
mean_cr_group_matrix <- matrix(pval_group_df[rownames(hmap_group_final), "CR_mean"], ncol = 1, dimnames = list(rownames(hmap_group_final), "pCR mean"))

mean_cr_range <- range(mean_cr_group_matrix, na.rm = T); mean_cr_range
col_mean_cr_pval <- colorRamp2(c(0, mean_cr_range[2]), c("white", "#4FAE9A"))

# Mean CR abundance 타일 생성
# 자동정렬유도 포함 코드
hmap_mean_cr_group <- Heatmap(matrix          = mean_cr_group_matrix,
                           name            = "pCR mean",
                           col             = col_mean_cr_pval,
                           cluster_rows    = FALSE, # 군집화는 ht_main이 알아서 통제하므로 FALSE
                           cluster_columns = FALSE,
                           width           = unit(0.5, "cm"),
                           show_row_names  = TRUE,  # 최종 대사물질 이름은 여기서 출력
                           row_names_gp    = gpar(fontsize = 10),
                           # -log10(P) 레전드 수평 설정
                           heatmap_legend_param = list(
                             title            = "pCR mean",
                             title_position   = "topcenter",
                             legend_direction = "horizontal"),
                           cell_fun = function(j, i, x, y, w, h, fill) {
                             if (!is.na(fill)) {
                               grid.rect(x, y, w, h, gp = gpar(fill = fill, col = "grey60", lwd = 0.4))
                             } else {
                               grid.rect(x, y, w, h, gp = gpar(fill = "white", col = "grey60", lwd = 0.4))
                             }
                           }); hmap_mean_cr_group

# nonCR group
mean_noncr_group_matrix <- matrix(pval_group_df[rownames(hmap_group_final), "nonCR_mean"], ncol = 1, dimnames = list(rownames(hmap_group_final), "non-pCR mean"))

mean_noncr_range <- range(mean_noncr_group_matrix, na.rm = T); mean_noncr_range
col_mean_noncr_pval <- colorRamp2(c(0, mean_noncr_range[2]), c("white", "#DE7872"))

# Mean nonCR abundance 타일 생성
# 자동정렬유도 포함 코드
hmap_mean_noncr_group <- Heatmap(matrix          = mean_noncr_group_matrix,
                              name            = "non-pCR mean",
                              col             = col_mean_noncr_pval,
                              cluster_rows    = FALSE, # 군집화는 ht_main이 알아서 통제하므로 FALSE
                              cluster_columns = FALSE,
                              width           = unit(0.5, "cm"),
                              show_row_names  = TRUE,  # 최종 대사물질 이름은 여기서 출력
                              row_names_gp    = gpar(fontsize = 10),
                              # -log10(P) 레전드 수평 설정
                              heatmap_legend_param = list(
                                title            = "non-pCR mean",
                                title_position   = "topcenter",
                                legend_direction = "horizontal"),
                              cell_fun = function(j, i, x, y, w, h, fill) {
                                if (!is.na(fill)) {
                                  grid.rect(x, y, w, h, gp = gpar(fill = fill, col = "grey60", lwd = 0.4))
                                } else {
                                  grid.rect(x, y, w, h, gp = gpar(fill = "white", col = "grey60", lwd = 0.4))
                                }
                              }); hmap_mean_noncr_group


# KO group annotation 타일
ko_colors <- c("Energy metabolism"      = "#F4C95D",
               "Biomolecule metabolism" = "#E7A76C",
               "Information processing" = "#7FB3E6",
               "Cellular processes"     = "#B9A3E3",
               "Ecological interaction" = "#7ABF8A")

category_group_matrix <- matrix(pval_group_df[rownames(hmap_group_final), "upper_category"], ncol = 1, dimnames = list(rownames(hmap_group_final), "Category"))

# KO group 타일 생성
# 자동정렬유도 포함 코드
hmap_category_group <- Heatmap(matrix          = category_group_matrix,
                               name            = "Category",
                               col             = ko_colors,
                               cluster_rows    = FALSE, # 군집화는 ht_main이 알아서 통제하므로 FALSE
                               cluster_columns = FALSE,
                               width           = unit(0.5, "cm"),
                               show_row_names  = TRUE,  # 최종 대사물질 이름은 여기서 출력
                               row_names_gp    = gpar(fontsize = 10),
                               # -log10(P) 레전드 수평 설정
                               heatmap_legend_param = list(
                                 title            = "Category",
                                 title_position   = "topcenter",
                                 legend_direction = "horizontal"),
                               cell_fun = function(j, i, x, y, w, h, fill) {
                                 if (!is.na(fill)) {
                                   grid.rect(x, y, w, h, gp = gpar(fill = fill, col = "grey60", lwd = 0.4))
                                 } else {
                                   grid.rect(x, y, w, h, gp = gpar(fill = "white", col = "grey60", lwd = 0.4))
                                 }
                               }); hmap_category_group

draw(hmap_main_group + hmap_pval_group + hmap_lfs_group + hmap_category_group,
     heatmap_legend_side  = "bottom",
     annotation_legend_side = "bottom",
     merge_legend         = TRUE,
     padding              = unit(c(3, 3, 5, 75), "mm"))

# 파일 저장
svg("Figure/02 Gene/05-1-ko-heatmap-group.svg", 
    width = 12, height = 10)
draw(hmap_main_group + hmap_pval_group + hmap_lfs_group + hmap_category_group,
     heatmap_legend_side = "bottom",
     annotation_legend_side = "bottom",
     merge_legend = TRUE,
     padding = unit(c(3, 3, 5, 75), "mm"))
dev.off()

# ========================================
save.image(file = "RData/02_KO 260624.RData")
