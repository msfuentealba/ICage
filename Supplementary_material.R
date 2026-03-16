library(writexl)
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

#supplementary table 1
cutoff <- 200000
all <- tibble()
for (d in c("cognitive","psychological","locomotion","vitality","sensory")) {
  print(d)
  domain <- read_rds(paste0("./output/processed/domains/",d,".rds"))
  samples <- colSums(!is.na(domain)) %>% enframe %>% set_names("feature","n")
  domain <- domain[,colSums(!is.na(domain))>cutoff]
  domain <- domain %>% na.omit
  labels <- colnames(domain)
  all <- rbind(all, tibble(domain = str_to_sentence(d), feature = labels) %>% left_join(samples))
}

all_fields <- read_tsv("./data/field.txt") %>% mutate(field_id = as.character(field_id))
all <- all %>% left_join(all_fields[,1:2] %>% set_names("field_id","feature"))
all <- all %>% group_by(domain, feature) %>% summarise(field_id = paste0(field_id, collapse = ", "), n = unique(n))
all$field_id[all$feature=="Hand grip strength"] <- "46, 47"
colnames(all) <- c("IC domain","Description","UKB Field","Sample size")
sheet1 <- all

#supplementary table 2
ukb_fields <- readxl::read_xlsx("../achiles/data/UKBB_HRS.xlsx") %>% dplyr::select(UKB,Description) %>% set_names("code","name") %>% mutate(code = as.character(code))

clinical <- do.call("rbind", lapply(list.files("./output/models/clinical", full.names = TRUE), function(x) read_rds(x))) %>% dplyr::select(domain,coef,pred) %>% set_names("domain","coef","preds")
biochemistry <- do.call("rbind", lapply(list.files("./output/models/biochemistry", full.names = TRUE), function(x) read_rds(x))) %>% set_names("domain","coef","preds")
proteomics <- do.call("rbind", lapply(list.files("./output/models/proteomics", full.names = TRUE), function(x) read_rds(x))) %>% set_names("domain","coef","preds")
clinical_proteomics <- do.call("rbind", lapply(list.files("./output/models/clinical_proteomics", full.names = TRUE), function(x) read_rds(x))) %>% set_names("domain","coef","preds")
clinical_biochemistry <- do.call("rbind", lapply(list.files("./output/models/clinical_biochemistry", full.names = TRUE), function(x) read_rds(x))) %>% set_names("domain","coef","preds")
clinical_proteomics_biochemistry <- do.call("rbind", lapply(list.files("./output/models/clinical_proteomics_biochemistry", full.names = TRUE), function(x) read_rds(x))) %>% set_names("domain","coef","preds")

clinical <- clinical %>% dplyr::select(domain,coef) %>% unnest(coef) %>% mutate(domain = str_to_sentence(domain), name = str_replace_all(name, "`", ""), name = str_to_sentence(name)) %>% set_names("Domain","Feature","Coefficient")
biochemistry <- biochemistry %>% dplyr::select(domain,coef) %>% unnest(coef) %>% left_join(ukb_fields, by = c("gene" = "code")) %>% mutate(gene = ifelse(!is.na(name), name, gene)) %>% dplyr::select(-name) %>% set_names("Domain","Feature","Coefficient")
proteomics <- proteomics %>% dplyr::select(domain,coef) %>% unnest(coef) %>% set_names("Domain","Feature","Coefficient")
clinical_proteomics <- clinical_proteomics %>% dplyr::select(domain,coef) %>% unnest(coef) %>% set_names("Domain","Feature","Coefficient")
clinical_biochemistry <- clinical_biochemistry %>% dplyr::select(domain,coef) %>% unnest(coef) %>% left_join(ukb_fields, by = c("feature" = "code")) %>% mutate(feature = ifelse(!is.na(name), name, feature)) %>% dplyr::select(-name) %>% set_names("Domain","Feature","Coefficient")
clinical_proteomics_biochemistry <- clinical_proteomics_biochemistry %>% dplyr::select(domain,coef) %>% unnest(coef) %>% left_join(ukb_fields, by = c("feature" = "code")) %>% mutate(feature = ifelse(!is.na(name), name, feature)) %>% dplyr::select(-name) %>% set_names("Domain","Feature","Coefficient")

sheet2 <- rbind(clinical %>% mutate(Data = "Clinical"),
             biochemistry %>% mutate(Data = "Biochemistry"),
             proteomics %>% mutate(Data = "Proteomics"),
             clinical_proteomics %>% mutate(Data = "Clinical + Proteomics"),
             clinical_biochemistry %>% mutate(Data = "Clinical + Biochemistry"),
             clinical_proteomics_biochemistry %>% mutate(Data = "Clinical + Proteomics + Biochemistry")) %>% dplyr::select(Data,Domain,Feature,Coefficient)
sheet2$Domain <- str_to_sentence(sheet2$Domain)
sheet2$Feature[sheet2$Feature=="age"] <- "Age"
sheet2$Feature[sheet2$Feature=="Sex"] <- "Sex"

data_to_save <- list(
  "Sup. Table 1" = sheet1, 
  "Sup. Table 2" = sheet2
)

write_xlsx(data_to_save, path = "./output/figures/Supplementary_Tables.xlsx")

#supplementary figure 1
data <- do.call("rbind", lapply(list.files("./output/models/proteomics/", full.names = TRUE), function(x) read_rds(x) %>% mutate(domain = gsub(".rds","",basename(x)))))
data <- data %>% dplyr::select(domain,coef) %>% unnest(coef) %>% filter(gene!="(Intercept)")
keep <- table(data$gene) %>% enframe %>% filter(value==1) %>% pull(name)

total <- table(data$gene) %>% enframe %>% nrow
values <- table(data$gene) %>% enframe %>% pull(value) %>% table %>% enframe %>% mutate(value = as.numeric(value))
p1 <- ggplot(values, aes(x = name, y = value, fill = name)) +
  geom_col(color = "black", width = 0.7) +
  geom_text(aes(label = value), vjust = -0.5) +
  theme_pubr(border = TRUE) +
  scale_fill_manual(values = c(colors$green[2], colors$green[3], colors$green[4], colors$green[5], colors$green[6])) +
  labs(
    x = "Associated domains", 
    y = "Number of features",
  ) +
  theme(legend.position = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)))

(table(data$gene) %>% enframe %>% pull(value) %>% table)/total
proteomics <- read_rds("./data/proteomics.rds")
results <- read_rds("./output/processed/age.rds") %>% ungroup %>% dplyr::select(eid,age) %>% unique %>% filter(eid%in%rownames(proteomics))
proteomics <- proteomics[results$eid,]
genes <- table(data$gene) %>% enframe %>% set_names("gene","freq") %>% left_join(apply(proteomics, 2, function(x) cor(x,results$age)) %>% enframe %>% set_names("gene","r"))
p2 <- ggplot(genes %>% mutate(freq = as.character(freq)), aes(freq, abs(r), group = freq, color = freq))+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(alpha = 0.2, width = 0.3)+
  stat_summary(
    fun = median, 
    geom = "text", 
    aes(label = after_stat(round(y, 3))), 
    vjust = -0.25,           # Adjust this to move text higher or lower
    color = "red"        # Keeps text readable against colored points
  ) +
  theme_pubr(border = TRUE)+
  scale_color_manual(values = c(colors$green[2],colors$green[3],colors$green[4],colors$green[5],colors$green[6]))+
  labs(x = "Associated domains", y = "Absolute age correlation")+
  theme(legend.position = "none")

pdf(file = "./output/figures/Sup_Figure1.pdf", width=8.30, height=3.65) 
plot_grid(p1, p2, nrow = 1, labels = c("a","b"))
dev.off()
