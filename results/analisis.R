#!/usr/bin/env Rscript
# Statistical analysis of the ant hill model (anthill.c)
suppressMessages({library(readr); library(dplyr); library(tidyr); library(ggplot2)})

args <- commandArgs(trailingOnly = TRUE)
csv_path <- if (length(args) >= 1) args[1] else "results/experiments.csv"
out_dir  <- if (length(args) >= 2) args[2] else "results/figures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create("results", showWarnings = FALSE, recursive = TRUE)

d <- read_csv(csv_path, show_col_types = FALSE)
temp_labels <- c("1"="Temperate","2"="Tropical","3"="Arid","4"="Wintry")
food_labels <- c("1"="Standard","2"="Abundant","3"="Scarce")
d <- d %>% mutate(
  temp = factor(temp_id, levels=names(temp_labels), labels=temp_labels),
  food = factor(food_id, levels=names(food_labels), labels=food_labels),
  pop_label = factor(init_workers, levels=c(50,200,800), labels=c("Small (50)","Medium (200)","Large (800)")),
  extinct = as.integer(extinct)
)

cat("=== DATASET SUMMARY ===\n")
cat("Total runs:", nrow(d), "\n")
cat("Global extinction rate:", round(mean(d$extinct)*100,2), "%\n\n")

cat("=== DESCRIPTIVE STATISTICS ===\n")
s <- d %>% summarise(across(c(final_workers,peak_workers,final_larvae,peak_larvae,final_food,min_food,repro_reserve),
  list(mean=mean, sd=sd, min=min, max=max), .names="{.col}_{.fn}"), extinct_rate=mean(extinct)*100)
print(as.data.frame(s), digits=3)
cat("\n")

cat("=== TWO-WAY ANOVA (final workers) ===\n")
print(summary(aov(final_workers ~ temp * food, data=d)))
cat("\n=== TWO-WAY ANOVA (peak workers) ===\n")
print(summary(aov(peak_workers ~ temp * food, data=d)))
cat("\n=== LINEAR REGRESSION ===\n")
print(summary(lm(final_workers ~ temp + food + init_workers, data=d)))
cat("\n")

# Summary tables
by_tf <- d %>% group_by(temp, food) %>% summarise(
  mean_final=mean(final_workers), sd_final=sd(final_workers),
  mean_peak=mean(peak_workers), mean_final_food=mean(final_food),
  extinct_pct=mean(extinct)*100, .groups="drop")
write_csv(by_tf, file.path("results","summary_temp_food.csv"))
by_pop <- d %>% group_by(pop_label, temp) %>% summarise(
  mean_final=mean(final_workers), mean_peak=mean(peak_workers),
  extinct_pct=mean(extinct)*100, .groups="drop")
write_csv(by_pop, file.path("results","summary_population_temp.csv"))

# Plots
theme_set(theme_minimal(base_size=12))

p1 <- ggplot(d, aes(x=temp, y=final_workers, fill=food)) + geom_boxplot(alpha=0.8, outlier.size=0.8) +
  scale_fill_brewer(palette="Set2") + labs(title="Final worker population by temperature and food",
  x="Temperature profile", y="Final workers (day 365)", fill="Food") + theme(legend.position="bottom")
ggsave(file.path(out_dir,"boxplot_final_workers.png"), p1, width=8, height=5, dpi=150)

p2 <- ggplot(d, aes(x=temp, y=peak_workers, fill=food)) + geom_boxplot(alpha=0.8, outlier.size=0.8) +
  scale_fill_brewer(palette="Set2") + labs(title="Peak worker population by temperature and food",
  x="Temperature profile", y="Workers (maximum)", fill="Food") + theme(legend.position="bottom")
ggsave(file.path(out_dir,"boxplot_peak_workers.png"), p2, width=8, height=5, dpi=150)

extinct_tbl <- d %>% group_by(temp, food) %>% summarise(extinction_rate=mean(extinct)*100, .groups="drop")
p3 <- ggplot(extinct_tbl, aes(x=temp, y=extinction_rate, fill=food)) + geom_col(position="dodge", width=0.7) +
  scale_fill_brewer(palette="Set2") + labs(title="Colony extinction rate (%) by condition",
  x="Temperature profile", y="Extinction (%)", fill="Food") + theme(legend.position="bottom")
ggsave(file.path(out_dir,"bar_extinction.png"), p3, width=8, height=5, dpi=150)

p4 <- ggplot(by_tf, aes(x=temp, y=mean_final_food, fill=food)) + geom_col(position="dodge", width=0.7) +
  scale_fill_brewer(palette="Set2") + labs(title="Mean food reserve at end (day 365)",
  x="Temperature profile", y="Final food (eu)", fill="Food") + theme(legend.position="bottom")
ggsave(file.path(out_dir,"bar_final_food.png"), p4, width=8, height=5, dpi=150)

p5 <- ggplot(d, aes(x=factor(init_workers), y=final_workers, fill=temp)) + geom_boxplot(alpha=0.8, outlier.size=0.8) +
  scale_fill_brewer(palette="Set1") + labs(title="Effect of initial size on final population",
  x="Initial workers", y="Final workers", fill="Temperature") + theme(legend.position="bottom")
ggsave(file.path(out_dir,"boxplot_init_vs_final.png"), p5, width=8, height=5, dpi=150)

p6 <- ggplot(by_tf, aes(x=temp, y=food, fill=mean_final)) + geom_tile(color="white") +
  geom_text(aes(label=round(mean_final)), color="black", size=4) +
  scale_fill_gradient(low="#f7fbff", high="#08519c") + labs(title="Mean final worker population (heatmap)",
  x="Temperature", y="Food", fill="Workers")
ggsave(file.path(out_dir,"heatmap_final_workers.png"), p6, width=7, height=5, dpi=150)

p7 <- ggplot(d, aes(x=temp, y=repro_reserve, fill=food)) + geom_boxplot(alpha=0.8, outlier.size=0.8) +
  scale_fill_brewer(palette="Set2") + labs(title="Queen's reproductive reserve (fat body)",
  x="Temperature profile", y="Final fat body (eu)", fill="Food") + theme(legend.position="bottom")
ggsave(file.path(out_dir,"boxplot_repro_reserve.png"), p7, width=8, height=5, dpi=150)

cat("\n=== GENERATED FIGURES ===\n")
cat(paste(list.files(out_dir, pattern="\\.png$", full.names=FALSE), collapse="\n"), "\n")
