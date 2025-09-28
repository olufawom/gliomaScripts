library(ggplot2)
library(ggpubr)

ggplot(GBM_Progression, aes(x =GBM_Progression$`Age at Diagnosis`, y =GBM_Progression$`Computational Tumor Purity`)) +
  geom_point(aes(color = GBM_Progression$`Reported MS Istatus`), size = 2) +
  labs(x = "Patient Age (years)", y = "Computational Tumor Purity ") +
  geom_smooth(method = "lm", se = TRUE, color = "red")

ggplot(GBM_Progression, aes(x =GBM_Progression$`Age at Diagnosis`, y =GBM_Progression$`Computational Tumor Purity`)) +
  geom_point(aes(color = GBM_Progression$`Reported MS Istatus`), size = 2) +
  labs(x = "Patient Age (years)", y = "Computational Tumor Purity ") +
  geom_smooth(method = "lm", se = TRUE, color = "red")

# Create the linear model
model <- lm(mut_standard~ GBM_Progression$`Age at Diagnosis`)
# Calculate the R^2 value
r2 <- summary(model)$r.squared
# Create the plot
p <- ggplot(GBM_Progression, aes(x = `Age at Diagnosis`, y = `Computational Tumor Purity`)) +
  geom_point(aes(color = `Reported MS Istatus`), size = 2) +
  labs(x = "Patient Age (years)", y = "Computational Tumor Purity") +
  geom_smooth(method = "lm", se = TRUE, color = "red") +
  annotate("text", x = 30000, y = 1, label = paste("R^2 =", round(r2, 2)), hjust = "right", vjust = "top")
print(p)

# Example data
# Count of non-NA values per row
genout$nonNA_count <- rowSums(!is.na(genout))

p <- ggplot(GBM_Progression, aes(x = `Age at Diagnosis`, y = normalized_mut)) +
  geom_point(aes(color = `Reported MS Istatus`), size = 2) +
  labs(x = "Patient Age (years)", y = "Normalized Mutation Count") +
  geom_smooth(method = "lm", se = TRUE, color = "red") +
  annotate("text", x = 30000, y = 1, label = paste("R^2 =", round(r2, 2)), hjust = "right", vjust = "top")
print(p)


# Let's say 'data' is your data frame and 'var' is the variable you want to normalize
normalized_mut <- (genout$nonNA_count - min(genout$nonNA_count)) / (max(genout$nonNA_count) - min(genout$nonNA_count))

age <- GBM_Progression$`Age at Diagnosis`
model <- lm(normalized_mut~ age)
r2 <- summary(model)$r.squared
r2

ggplot(pca_dat, aes(x=pca_dat$`Medicare Advantage`, y=pca_dat$`Median Price All DRGs`, color = Volume)) +
  geom_point(size=2) + 
  geom_smooth(aes(color = Volume, fill = Volume), method=lm, fullrange = TRUE) + 
  facet_wrap(~Volume) +
  labs(x = "Medicare Advantage %", y = "Median Payer Negotiated Price ($)") +
  scale_x_continuous(labels = scales::comma) +
  scale_y_continuous(labels = scales::comma) + 
  ggpubr::stat_cor(aes(color = Volume), label.x = 3, label.y =150000)