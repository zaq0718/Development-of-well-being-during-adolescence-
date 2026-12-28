
# ============================================================
# Figure A1: Predicted Age-Related Mean-Level Changes (dyear) 
# in the Positive Aspect of Well-Being from Ages 10 to 19
# Date: 2026-27-12
# ============================================================

# 1. Load required packages
# ------------------------------------------------------------
library(ggplot2)


# 2. Extracted meta-regression coefficients:
# The linear meta-regression model predicting annualized Cohen's d
# ------------------------------------------------------------

intercept  <- -0.0417
age_coef   <-  0.0238
center_age <- 13.58


# 3. Calculate predicted effect sizes
# ------------------------------------------------------------

pred_data <- data.frame(
  age = seq(10, 19)
)

pred_data$age_centered <- pred_data$age - center_age

pred_data$predicted_change <-
  intercept + age_coef * pred_data$age_centered

# Display predicted values
print(pred_data)


# 4. Calculate zero-crossing age
# ------------------------------------------------------------

zero_age <- center_age - intercept / age_coef

cat(
  "Age at which predicted Cohen's d = 0:",
  round(zero_age, 2),
  "\n"
)


# 5. Define horizontal reference lines
# ------------------------------------------------------------

reference <- data.frame(
  y = c(0, -0.04),
  line = c(
    "No change (d = 0)",
    "Average annual effect size (d = -0.04)"
  )
)


# 6. Create APA-style figure
# ------------------------------------------------------------

p <- ggplot(
  pred_data,
  aes(x = age, y = predicted_change)
) +
  
  # 1. Predicted age-related trend
  geom_line(
    aes(linetype = "Predicted age-related trend"),
    color = "black",
    linewidth = 1
  ) +
  
  # 2. Horizontal reference lines
  geom_hline(
    data = reference,
    aes(
      yintercept = y,
      linetype = line
    ),
    color = "black",
    linewidth = 0.7,
    inherit.aes = FALSE
  ) +
  
  # 3. Line styles and legend without title
  scale_linetype_manual(
    name = NULL,
    values = c(
      "Predicted age-related trend" = "longdash",
      "No change (d = 0)" = "dotted",
      "Average annual effect size (d = -0.04)" = "solid"
    ),
    breaks = c(
      "Predicted age-related trend",
      "No change (d = 0)",
      "Average annual effect size (d = -0.04)"
    )
  ) +
  
  # 4. Add points at each age
  geom_point(
    data = subset(pred_data, age %in% 10:19),
    aes(x = age, y = predicted_change),
    shape = 16,
    size = 2.5,
    color = "black",
    inherit.aes = FALSE
  ) +
  
  # 5. X-axis settings
  scale_x_continuous(
    breaks = 10:19,
    limits = c(10, 19),
    expand = expansion(mult = 0)
  ) +
  
  # 6. Y-axis settings
  scale_y_continuous(
    breaks = seq(-0.14, 0.10, by = 0.02),
    labels = function(x) sprintf("%.2f", x)
  ) +
  
  coord_cartesian(
    ylim = c(-0.14, 0.10)
  ) +
  
  # 7. Axis labels
  labs(
    x = "Age (years)",
    y = expression("Predicted mean-level change (annualized Cohen's " * italic(d) * ")")
  ) +
  
  # 8. APA-style theme
  theme_classic(
    base_size = 12,
    base_family = "sans"
  ) +
  
  theme(
    axis.title = element_text(
      size = 14,
      color = "black"
    ),
    axis.text = element_text(
      size = 14,
      color = "black"
    ),
    axis.line = element_line(
      color = "black",
      linewidth = 0.5
    ),
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.5
    ),
    legend.position = "right",
    legend.text = element_text(
      size = 14,
      color = "black"
    ),
    legend.key.width = grid::unit(1.5, "cm")
  )



# 7. Display figure
# ------------------------------------------------------------

print(p)


# 8. Export publication-quality figure
# ------------------------------------------------------------

ggsave(
  filename = "APA_Positive_Wellbeing_Age_Trends.tiff",
  plot = p,
  width = 7,
  height = 5,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)
