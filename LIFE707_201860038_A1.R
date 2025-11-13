

library(dplyr)
library(tidyverse)
library(ggplot2)

epigenetics <- read.csv("LIFE707Epigenetics_201860038.csv", header = TRUE)

# Creates a subset of the columns relevant to the question and removes rows containing N/A and strips spaces
epigenetics <- epigenetics %>% drop_na() %>% mutate(Gender = trimws(Gender))
summary(epigenetics)

# Converts age_cg to a longer format for cleaner ggplot graph making
age_cg_longer <- epigenetics  %>%
  pivot_longer(cols = starts_with("cg"),
               names_to = "Methylation_Site",
               values_to = "cg_proportion")


# Creates a custom publication theme to save time not repeating it per graph - ChatGPT provided the exact specification
Publication_Theme <- theme_bw() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5),
    axis.title = element_text(size = 12),
    legend.title = element_text(face = "bold")
  )

# Generates scatter plots for age against methylation proportion with smoking and gender colours - I asked ChatGPT to generate a publisher consistent theme
S_age_cg_scatter <- ggplot(age_cg_longer,
                           aes(x = Age, y = cg_proportion, color = Smoking.Status))
S_age_cg_scatter + geom_point(alpha = 0.6) +
  xlab("Age (Years)") + ylab("Methylation Proportion") +
  facet_wrap (~ Methylation_Site) + 
  scale_color_discrete(name = "Smoking Status", labels = c("current" = "Current", "never" = "Never")) +
  ggtitle("CpG methylation against age",
          subtitle = "By smoking status") +
  Publication_Theme

G_age_cg_scatter <- ggplot(age_cg_longer, aes(x = Age, y = cg_proportion, color = Gender))
G_age_cg_scatter + geom_jitter(alpha = 0.6, width = 0.5, height = 0.02) +
  xlab("Age (Years)") + ylab("Methylation Proportion") +
  facet_wrap (~ Methylation_Site) +
  scale_color_discrete(name = "Sex", labels = c("f" = "Female", "m" = "Male")) +
  ggtitle("CpG methylation against age", subtitle = "By sex") +
  Publication_Theme

# Creates a 3x8 summary table to create grouped bar charts
smoking_cg <- age_cg_longer %>%
  group_by(Methylation_Site, Smoking.Status) %>%
  summarise(cg_proportion = mean(cg_proportion))

gender_cg <- age_cg_longer %>%
  group_by(Methylation_Site, Gender) %>%
  summarise(cg_proportion = mean(cg_proportion))

# passes error statistics to the smoking and gender tables for bar chart error bars
smoking_cg <- age_cg_longer %>%
  group_by(Methylation_Site, Smoking.Status) %>%
  summarise(
    mean_proportion = mean(cg_proportion),
    sd = sd(cg_proportion),
    n = n(),
    se = sd / sqrt(n),
  )

gender_cg <- age_cg_longer %>%
  group_by(Methylation_Site, Gender) %>%
  summarise(
    mean_proportion = mean(cg_proportion),
    sd = sd(cg_proportion),
    n = n(),
    se = sd / sqrt(n),  
  )

# Creates a grouped bar chart for smoking status and gender
smoking_cg_bar <- ggplot(smoking_cg,
                         aes(fill = Smoking.Status, x = Methylation_Site, y = mean_proportion)) +
  geom_bar(stat = "identity", position = position_dodge(0.9), width = 0.7) +
  geom_errorbar(aes(ymin = mean_proportion - se, ymax = mean_proportion + se),
                position = position_dodge(0.9), width = 0.2, size = 0.5) +
  labs(x = "Methylation Site", y = "Mean Methylation Proportion") +
  scale_fill_discrete(name = "Smoking Status", labels = c("current" = "Current", "never" = "Never")) +
  ggtitle("Mean CpG methylation per site", subtitle = "by smoking status") +
  Publication_Theme
smoking_cg_bar

gender_cg_bar <- ggplot(gender_cg,
                        aes(fill = Gender, x = Methylation_Site, y = mean_proportion)) +
  geom_bar(stat = "identity", position = position_dodge(0.9), width = 0.7) +
  geom_errorbar(aes(ymin = mean_proportion - se, ymax = mean_proportion + se),
                position = position_dodge(0.9), width = 0.2, size = 0.5) +
  labs(x = "Methylation Site", y = "Mean Methylation Proportion") +
  scale_fill_discrete(name = "Sex", labels = c("f" = "Female", "m" = "Male")) +
  ggtitle("Mean CpG methylation per site", subtitle = "by sex") +
  Publication_Theme
gender_cg_bar

# Spearmans Rank test for association between age and methylation proportion along with false discovery rate correction to control false positive rate
spearman_summary <- age_cg_longer %>% group_by(Methylation_Site) %>%
  summarise(
    p.value = cor.test(Age, cg_proportion, method = "spearman")$p.value,
    rho.value = cor.test(Age, cg_proportion, method = "spearman")$estimate
  ) %>%
  mutate(p.correction = p.adjust(p.value, method = "fdr"))

# A bunch of tables for each component we're doing a wilcoxon on cause R is dumb and collapses indentical values and everything is binary
age_cg_wide <- age_cg_longer %>%
  pivot_wider(names_from = Methylation_Site, values_from = cg_proportion)

male <- age_cg_wide %>%
  filter(Gender == "m")

female <- age_cg_wide %>%
  filter(Gender == "f")

smokers <- age_cg_wide %>%
  filter(Smoking.Status == "current")

non_smokers <- age_cg_wide %>%
  filter(Smoking.Status == "never")

# The wilcoxon tests for gender and smoking status for each CpG site [Future note: LOOP THESE WHEN I FIGURE OUT HOW TO AVOID HARD CODING] - Error trouble shooting using Chat GPT
wilcoxon_smoker_summary <- tibble(
  p.cg00050873 = wilcox.test(smokers$cg00050873, non_smokers$cg00050873, paired = FALSE)$p.value,
  U.cg00050873 = wilcox.test(smokers$cg00050873, non_smokers$cg00050873, paired = FALSE)$statistic,
  
  p.cg00212031 = wilcox.test(smokers$cg00212031, non_smokers$cg00212031, paired = FALSE)$p.value,
  U.cg00212031 = wilcox.test(smokers$cg00212031, non_smokers$cg00212031, paired = FALSE)$statistic,
  
  p.cg00213748 = wilcox.test(smokers$cg00213748, non_smokers$cg00213748, paired = FALSE)$p.value,
  U.cg00213748 = wilcox.test(smokers$cg00213748, non_smokers$cg00213748, paired = FALSE)$statistic
)


wilcoxon_gender_summary <- tibble(
  p.cg00050873 = wilcox.test(male$cg00050873, female$cg00050873, paired = FALSE)$p.value,
  U.cg00050873 = wilcox.test(male$cg00050873, female$cg00050873, paired = FALSE)$statistic,
  
  p.cg00212031 = wilcox.test(male$cg00212031, female$cg00212031, paired = FALSE)$p.value,
  U.cg00212031 = wilcox.test(male$cg00212031, female$cg00212031, paired = FALSE)$statistic,
  
  p.cg00213748 = wilcox.test(male$cg00213748, female$cg00213748, paired = FALSE)$p.value,
  U.cg00213748 = wilcox.test(male$cg00213748, female$cg00213748, paired = FALSE)$statistic
)

# A summary statistics table for gender and smoking status and age for report use
gender_summary <- age_cg_wide %>%
  group_by(Gender) %>%
  summarise(
    n = n(),
    age_median = median(Age),
    age_min = min(Age),
    age_max = max(Age),
    cg00050873_mean = mean(cg00050873),
    cg00050873_sd   = sd(cg00050873),
    cg00212031_mean = mean(cg00212031),
    cg00212031_sd   = sd(cg00212031),
    cg00213748_mean = mean(cg00213748),
    cg00213748_sd   = sd(cg00213748)
  )

smoking_summary <- age_cg_wide %>%
  group_by(Smoking.Status) %>%
  summarise(
    n = n(),
    age_median = median(Age),
    age_min = min(Age),
    age_max = max(Age),
    cg00050873_mean = mean(cg00050873),
    cg00050873_sd   = sd(cg00050873),
    cg00212031_mean = mean(cg00212031),
    cg00212031_sd   = sd(cg00212031),
    cg00213748_mean = mean(cg00213748),
    cg00213748_sd   = sd(cg00213748)
  )

summary_table <- bind_rows(
  mutate(gender_summary, Group = Gender) %>%
    select(Group, everything(), -Gender),
  mutate(smoking_summary, Group = Smoking.Status) %>%
    select(Group, everything(), -Smoking.Status)
)

# Table manipulation for the wilcoxon summary tables for cleaner look in the report
## Adapted from Stack overflow code and chatgpt troubleshooting
wilcoxon_smoker_summary <- wilcoxon_smoker_summary %>%
  pivot_longer(
    cols = everything(),
    names_to = c("Type", "CpG"),
    names_sep = "\\."
  ) %>%
  pivot_wider(
    names_from = Type,
    values_from = value
  ) %>%
  rename(
    "CpG Site" = CpG,
    "U value" = U,
    "p value" = p
  )

# Extracts P values from smoker wilcoxon
p_values_smoker <- c(
  wilcoxon_smoker_summary$"p value"[1],
  wilcoxon_smoker_summary$"p value"[2], 
  wilcoxon_smoker_summary$"p value"[3]
)

adjusted_p_smoker <- p.adjust(p_values_smoker, method = "fdr")

# adds the adjusted p value to the summary table
wilcoxon_smoker_summary <- wilcoxon_smoker_summary %>%
  mutate(
    `FDR adjusted p` = adjusted_p_smoker  
  )

wilcoxon_gender_summary <- wilcoxon_gender_summary %>%
  pivot_longer(
    cols = everything(),
    names_to = c("Type", "CpG"),
    names_sep = "\\."
  ) %>%
  pivot_wider(
    names_from = Type,
    values_from = value
  ) %>%
  rename(
    "CpG Site" = CpG,
    "U Value" = U,
    "p Value" = p
  )

# Extracts P values from smoker wilcoxon
p_values_gender <- c(
  wilcoxon_gender_summary$`p Value`[1],  # Use backticks
  wilcoxon_gender_summary$`p Value`[2], 
  wilcoxon_gender_summary$`p Value`[3]
)

adjusted_p_gender <- p.adjust(p_values_gender, method = "fdr")

# adds the adjusted p value to the gender table
wilcoxon_gender_summary <- wilcoxon_gender_summary %>%
  mutate(
    `FDR adjusted p` = adjusted_p_gender  # Add as new column
  )

# Write statements for tables
write.table(summary_table, 
          file = "Summary_Table.csv",
          row.names = FALSE)

write.table(spearman_summary, 
          file = "Spearmans_Summary.csv",
          row.names = FALSE)

write.table(wilcoxon_gender_summary, 
          file = "Wilcoxen_Gender_Summary.csv",
          row.names = FALSE)

write.table(wilcoxon_smoker_summary, 
          file = "Wilcoxen_Smoker_Summary.csv",
          row.names = FALSE)