library(ggpmisc)
library(ggpubr)
library(tidyverse)
library(data.table)
library(survival)
library(caret)  
library(RColorBrewer)
library(circlize)
library(ComplexHeatmap)

colors <- list(
  tone = c("#f6f2ed","#dedbca","#c4c0a5","#a59f83","#878264","#5e5948"),
  grey = c("#e5e4e8","#c5c9d6","#959fb3","#6e788c","#425468","#1b2942"),
  olive = c("#f2edb2","#dbdc63","#c4c400","#95a008","#637314","#304215"),
  green = c("#d7e5c5","#9fc978","#5db342","#41912f","#1d6e29","#0e3716"),
  teal = c("#c9e4ef","#96ced3","#48bcbc","#00959f","#006479","#003547"),
  blue = c("#c5e4fb","#9bc9e8","#5495ce","#006eae","#01478c","#002259"),
  purple = c("#e9d3e7","#d1a9ce","#b678b3","#a44990","#792373","#430b4d"),
  red = c("#f5cfc9","#e9a0a4","#db6463","#c5373c","#9c241b","#730c0d"),
  orange = c("#fbdcbc","#f9bd7b","#f29741","#e96700","#b34a00","#832a00"),
  yellow = c("#ffedc1","#f7dc86","#e8c54d","#ca9a23","#9b730a","#685409"),
  skin = c("#f6e5d3","#dcbc9f","#bc9778","#906852","#734d3d","#422a17"))
tone <- 3

age_transformation <- function(age,xb){
  m.age=mean(age)
  sd.age=sd(age)
  m.cox=mean(xb)
  sd.cox=sd(xb)
  Y0 <- xb
  Y=(Y0-m.cox)/sd.cox
  bioage <- as.numeric((Y*sd.age)+m.age)
  return(bioage)  
}

calc_aa <- function(x,age,sex){
  return(resid(lm(x~age+sex)))
}

results <- do.call("rbind", lapply(list.files("./output/models/clinical/", full.names = TRUE), function(x) read_rds(x)))
results$domain <- str_to_sentence(results$domain)
results <- results %>% dplyr::select(domain,pred) %>% unnest(pred)
common <- table(results$eid) %>% enframe %>% filter(value==5) %>% pull(name)
results <- results %>% filter(eid%in%common)
results <- results %>% group_by(domain) %>% mutate(ic_age = age_transformation(age,risk)) %>% na.omit
results <- results %>% group_by(domain) %>% mutate(ic_acc = resid(lm(ic_age~age))) %>% na.omit
results_fixed <- results

#figure a
results <- results_fixed %>% group_by(domain) %>% mutate(r = cor(age,risk)) 
add_variables <- do.call("rbind", lapply(list.files("./output/models/clinical/", full.names = TRUE), function(x) read_rds(x)))
add_variables <- add_variables %>% dplyr::select(domain,c,nfeatures) %>% unnest(c) %>% group_by(domain,nfeatures) %>% summarise(c = mean(c))
add_variables$domain <- str_to_sentence(add_variables$domain)
results <- results %>% left_join(add_variables)

a <- ggplot(results, aes(age, ic_age, fill = domain, color = domain))+
  geom_point(shape = 21, alpha = 0.2, size = 1.5, color = "white")+
  stat_correlation(label.x = 0.95, label.y = 0.17, color = "black", parse = FALSE, aes(label = paste("Features = ",paste0(nfeatures))))+
  stat_correlation(label.x = 0.95, label.y = 0.10, color = "black", parse = FALSE, aes(label = paste("C-index = ",paste0(round(c,2)))))+
  stat_correlation(label.x = 0.95, label.y = 0.03, color = "black", parse = FALSE, aes(label = paste("R = ",paste0(round(r,2)))))+
  scale_fill_manual(values = c(colors$red[tone],colors$blue[tone],colors$teal[tone],colors$orange[tone],colors$yellow[tone]))+
  scale_color_manual(values = c(colors$red[5],colors$blue[5],colors$teal[5],colors$orange[5],colors$yellow[5]))+
  geom_smooth(method = "lm")+
  geom_abline(slope = 1, lty = 3)+
  facet_wrap(.~domain, nrow = 1)+
  theme_pubr(border = TRUE)+
  labs(x = "Age", y = "IC age")+
  theme(legend.position = "none")

#figure b
results_sex <- results_fixed %>% group_by(domain,sex) %>% summarise(mean = Rmisc::CI(ic_acc, ci = 0.99)[2], lower = Rmisc::CI(ic_acc, ci = 0.99)[3], upper = Rmisc::CI(ic_acc, ci = 0.99)[1]) %>% mutate(sex = ifelse(sex==0,"Female","Male"))
results_sex$domain <- factor(results_sex$domain, levels = results_sex %>% group_by(domain) %>% summarise(sum = sum(abs(mean))) %>% arrange(sum) %>% pull(domain))

b <- ggplot(results_sex, aes(x = domain, y = mean, fill = sex, group = sex)) +
  geom_bar(stat = "identity", position = "identity", width = 0.6, alpha = 0.7) +  
  geom_errorbar(aes(ymin = lower, ymax = upper), position = "identity", width = 0.2) + 
  theme_pubr(border = TRUE) +
  scale_fill_manual(values = c(colors$orange[[2]], colors$green[[2]])) +
  geom_hline(yintercept = 0, lty = 3) +
  coord_flip() +
  ylim(c(-3, 3)) +
  labs(x = "Domain", y = "Mean IC age acceleration", fill = "Sex") +
  geom_text(aes(label = round(mean, 2), 
                y = mean, 
                hjust = ifelse(mean > 0, -0.2, 1.2)), 
            position = "identity")

#figure c
results <- do.call("rbind", lapply(list.files("./output/models/clinical/", full.names = TRUE), function(x) read_rds(x)))
results$domain <- str_to_sentence(results$domain)
results <- results %>% dplyr::select(domain,pred) %>% unnest(pred)
common <- table(results$eid) %>% enframe %>% filter(value==5) %>% pull(name)
results <- results %>% filter(eid%in%common)
results <- results %>% group_by(domain) %>% mutate(ic_age = age_transformation(age,risk)) %>% na.omit
results <- results %>% group_by(domain) %>% mutate(ic_acc = resid(lm(ic_age~age+sex))) %>% na.omit
write_rds(results, file = "./output/processed/age.rds")
mat <- reshape2::acast(results, eid~domain, value.var = "ic_acc")
cor_mat <- cor(mat)

col_fun <- colorRamp2(seq(-1,1,0.2), c(colors$blue[5:1],"white",colors$red[1:5]))
ht <- Heatmap(cor_mat,
              border = TRUE,
              rect_gp = gpar(col = "black", lwd = 1, lty = 3),
              cell_fun = function(j, i, x, y, w, h, col) {
                grid.text(round(cor_mat,2)[i, j], x, y, gp = gpar(fontsize = 12))
              },
              cluster_columns = TRUE,
              row_dend_side = "right",
              row_names_side = "left",
              cluster_rows = TRUE,
              show_row_names = TRUE,
              show_column_names = TRUE,
              show_row_dend = TRUE,
              show_column_dend = TRUE,
              #show_heatmap_legend = F,
              heatmap_legend_param = list(direction = "vertical", title = "R", title_position = "topcenter", legend_height = unit(4, "cm")),
              col = col_fun)

c <- grid.grabExpr({
  draw(ht, padding = unit(c(1, 1, 1, 7.5), "mm"))  # Draw heatmap only
})

## panel d
results <- read_rds("./output/processed/age.rds")
results <- results %>% group_by(domain) %>% mutate(ic_acc = scale(ic_acc)[,1]) %>% na.omit
diseases <- read_rds("./output/processed/diseases.rds")[,c("eid","disease")] %>% unique
comparison <- results %>% left_join(diseases, by = "eid", relationship = "many-to-many") %>% na.omit
mat <- comparison %>% group_by(domain,disease) %>% summarise(mean = mean(ic_acc), p = t.test(ic_acc, mu = 0)$p.value, n = n())
mat$fdr <- p.adjust(mat$p)
mat$domain <- str_to_sentence(mat$domain)
mat$disease <- factor(mat$disease, levels = mat %>% group_by(disease) %>% summarise(mean = mean(mean)) %>% arrange(desc(mean)) %>% pull(disease) %>% rev)
mat <- mat %>% left_join(mat %>% group_by(domain) %>% summarise(mean = mean(mean)) %>% set_names("domain","mean_domain"))

d <- ggplot(mat, aes(disease, mean, fill = domain, color = domain)) +
  geom_hline(aes(yintercept = mean_domain, color = domain), lty = 3, lwd = 0.5)+
  geom_point(data = mat %>% filter(fdr>0.05), shape = 16, size = 3, show.legend = TRUE, alpha = 0.7) +
  geom_point(data = mat %>% filter(fdr<0.05), shape = 21, size = 3, stroke = 1, color = "black", show.legend = TRUE, alpha = 0.7) +
  coord_flip() +
  theme_pubr() +
  theme(legend.position = "right") +
  scale_fill_manual(values = c(colors$red[tone],colors$blue[tone],colors$teal[tone],colors$orange[tone],colors$yellow[tone]))+
  scale_color_manual(values = c(colors$red[tone],colors$blue[tone],colors$teal[tone],colors$orange[tone],colors$yellow[tone]))+
  labs(x = "Disease", y = "Mean IC age acceleration", fill = "IC domain") +
  guides(size = "none", stroke = "none", color = "none", fill = guide_legend(override.aes = list(stroke = 0)))  

#panel e
all_fields <- read_tsv("./data/field.txt") %>% mutate(field_id = as.character(field_id))
subset <- read_rds("./output/processed/lifestyle.rds")
results <- read_rds("./output/processed/age.rds")

correlations <- tibble()
for (col in 2:ncol(subset)) {
  temp <- results %>% dplyr::select(domain,eid,ic_acc,age,sex) %>% left_join(subset[,c(1,col)]) %>% na.omit 
  field_id <- colnames(temp)[6]
  temp <- temp %>% set_names("domain","eid","ic_acc","age","sex","value") %>% group_by(domain) %>% summarise(r = cor.test(ic_acc,value)$estimate) %>% mutate(field_id = field_id)
  correlations <- rbind(correlations,temp)
}
correlations <- correlations %>% left_join(all_fields)
correlations$title[correlations$field_id=="Number of age-related diseases"] <- "Number of age-related diseases"
correlations$title[correlations$field_id=="Healthspan"] <- "Healthspan"
correlations$domain <- str_to_sentence(correlations$domain)

library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
col_fun <- colorRamp2(seq(-0.5,0.5,0.1),brewer.pal(11, "RdBu") %>% rev)
lgd = Legend(col_fun = col_fun, title = "NES",direction = "horizontal")

mat <- reshape2::acast(correlations, title~domain, value.var = "r")
mat <- mat[rowSums(abs(mat)>=0.05) %>% enframe %>% filter(value>0) %>% pull(name),]
mat <- mat[rowMeans(mat) %>% enframe %>% arrange(desc(value)) %>% pull(name),]
mat <- t(mat)

sq_legend = Legend(
  labels = c("> 0.3", "0.2 - 0.3", "0.1 - 0.2", "0.05 - 0.1"),
  title = "Effect Size",
  type = "lines",        # Changed from "points" to "lines"
  legend_gp = gpar(
    col = "black", 
    lwd = c(4, 3, 2, 1)  # Matches your cell_fun logic
  ),
  grid_width = unit(6, "mm") # Adjusts the length of the legend lines
)

ht <- Heatmap(mat,
              #rect_gp = gpar(col = "black", lwd = 1, lty = 3),
              border = TRUE,
              cell_fun = function(j, i, x, y, width, height, fill) {
                if (abs(mat[i,j])>0.3) {
                  grid.rect(x = x, y = y, width = width*0.8, height = height*0.8, gp = gpar(col = "black", fill = NA, lty = 1, lwd = 4))
                } else if (abs(mat[i,j])>0.2) {
                  grid.rect(x = x, y = y, width = width*0.8, height = height*0.8, gp = gpar(col = "black", fill = NA, lty = 1, lwd = 3))
                } else if (abs(mat[i,j])>0.1) {
                  grid.rect(x = x, y = y, width = width*0.8, height = height*0.8, gp = gpar(col = "black", fill = NA, lty = 1, lwd = 2))
                } else if (abs(mat[i,j])>0.05) {
                  grid.rect(x = x, y = y, width = width*0.8, height = height*0.8, gp = gpar(col = "black", fill = NA, lty = 1, lwd = 1))
                }
              },
              #row_title = "Lifestyle factor",
              column_title = "",
              cluster_columns = FALSE,
              row_dend_side = "right",
              column_names_gp = gpar(fontsize = 10),
              #column_names_rot = 75,
              clustering_method_rows = "ward.D2",
              clustering_method_columns = "ward.D2",
              cluster_rows = TRUE,
              show_row_names = TRUE,
              row_names_side = "left",
              row_title_side = "left",
              show_column_names = TRUE,
              show_row_dend = FALSE,
              show_heatmap_legend = TRUE,
              show_column_dend = FALSE,
              heatmap_legend_param = list(direction = "vertical", title = "R", title_position = "topcenter", legend_height = unit(4, "cm")),
              col = col_fun)

e <- grid.grabExpr({
  draw(ht, padding = unit(c(52, 1, 5, 5), "mm"),
  annotation_legend_list = list(sq_legend),
  merge_legend = TRUE) 
})

library(cowplot)
pdf(file = "./output/figures/Figure1.pdf", width = 15, height = 13.4) 
plot_grid(plot_grid(a, nrow = 1, labels = c("a")),
          plot_grid(b,c,d, nrow = 1, labels = c("b","c","d"), rel_widths = c(1,1.1,1.4)), 
          plot_grid(e, nrow = 1, labels = c("e")), 
          nrow = 3, rel_heights = c(1,1.1,1.6))
dev.off()


