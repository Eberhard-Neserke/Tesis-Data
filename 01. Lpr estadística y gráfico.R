# =========================================================
# Lpr | ANOVA automático + Figura con eje cortado (sin duplicar título ni eje Y)
# =========================================================

# --- Paquetes ---
install_if_missing <- function(pkgs){
  to_install <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
  if(length(to_install)) install.packages(to_install, dependencies = TRUE)
}
install_if_missing(c("tidyverse","car","rstatix","multcompView","patchwork","scales"))

library(tidyverse)
library(car)
library(rstatix)
library(multcompView)
library(patchwork)
library(scales)

# --- Parámetros ---
orden_trat <- c("WW","45 DD","45 RAD","120 DD","120 RAD","180 DD","180 RAD")
colores <- c(
  "WW"="#79CDCD","45 DD"="#FFD700","45 RAD"="#FFFF00",
  "120 DD"="#EE7600","120 RAD"="#FFA500",
  "180 DD"="#CD0000","180 RAD"="#FF3030"
)

# --- Datos ---
df <- tribble(
  ~treatment, ~sample, ~Lpr,
  "WW",1,"3,44E-10","WW",2,"4,86281E-10","WW",3,"3,19064E-10",
  "45 DD",1,"2,23069E-10","45 DD",2,"3,75672E-10","45 DD",3,"4,65379E-10",
  "45 RAD",1,"3,81221E-10","45 RAD",2,"2,84E-10","45 RAD",3,"4,65379E-10",
  "120 DD",1,"1,29609E-10","120 DD",2,"1,18378E-10","120 DD",3,"3,8851E-10",
  "120 RAD",1,"3,37E-10","120 RAD",2,"5,59603E-10","120 RAD",3,"2,29447E-10",
  "180 DD",1,"1,45551E-11","180 DD",2,"1,57818E-11","180 DD",3,"1,96143E-11",
  "180 RAD",1,"4,06365E-11","180 RAD",2,"5,03351E-11","180 RAD",3,"3,85935E-11"
) %>%
  mutate(Lpr = as.numeric(gsub(",", ".", Lpr)),
         sample = as.integer(sample),
         treatment = factor(treatment, levels = orden_trat))

# =========================================================
# Funciones auxiliares
# =========================================================
shapiro_by_group <- function(data, value, group){
  data %>%
    group_by({{group}}) %>%
    summarise(
      n = n(),
      W = ifelse(n>=3, shapiro.test({{value}})$statistic, NA_real_),
      p = ifelse(n>=3, shapiro.test({{value}})$p.value, NA_real_),
      .groups="drop"
    )
}

pairs_to_letters <- function(pairs_df, alpha = 0.05){
  if(nrow(pairs_df)==0) return(tibble(treatment=character(),letra=character()))
  pv <- pairs_df$p.adj
  names(pv) <- paste(pairs_df$group1,pairs_df$group2,sep="-")
  tibble::enframe(multcompView::multcompLetters(pv,threshold=alpha)$Letters,
                  name="treatment",value="letra")
}

build_summary <- function(data, value, group, letters_df){
  data %>%
    group_by({{group}}) %>%
    summarise(
      n=n(),
      media=mean({{value}},na.rm=TRUE),
      sd=sd({{value}},na.rm=TRUE),
      se=sd/sqrt(n),
      .groups="drop"
    ) %>%
    rename(treatment={{group}}) %>%
    left_join(letters_df,by="treatment") %>%
    mutate(letra=ifelse(is.na(letra),"",letra),
           treatment=factor(treatment,levels=orden_trat))
}

# =========================================================
# Supuestos y análisis
# =========================================================
shap <- shapiro_by_group(df,Lpr,treatment)
levene <- leveneTest(Lpr ~ treatment,data=df)
all_normal <- all(is.na(shap$p) | shap$p>0.05)
homog_levene <- levene$`Pr(>F)`[1]>0.05

letters_df <- tibble(treatment=factor(orden_trat,levels=orden_trat),letra="")%>%slice(0)
modelo <- NULL

if(all_normal && homog_levene){
  modelo <- "ANOVA + Tukey"
  mod <- aov(Lpr ~ treatment,data=df)
  tk <- TukeyHSD(mod)$treatment %>% as.data.frame() %>%
    rownames_to_column("comp") %>%
    separate(comp,into=c("group1","group2"),sep="-") %>%
    rename(p.adj=`p adj`) %>%
    select(group1,group2,p.adj)
  letters_df <- pairs_to_letters(tk,0.05)
} else if(all_normal && !homog_levene){
  modelo <- "Welch + Games-Howell"
  gh <- df %>% games_howell_test(Lpr ~ treatment) %>% select(group1,group2,p.adj)
  letters_df <- pairs_to_letters(gh,0.05)
} else {
  modelo <- "Kruskal + Dunn (BH)"
  dunn <- df %>% dunn_test(Lpr ~ treatment,p.adjust.method="BH") %>% select(group1,group2,p.adj)
  letters_df <- pairs_to_letters(dunn,0.05)
}

resumen <- build_summary(df,Lpr,treatment,letters_df)

# =========================================================
# FIGURA con eje cortado (solo un eje Y y un título)
# =========================================================
base_plot <- ggplot(resumen,aes(x=treatment,y=media,fill=treatment)) +
  geom_col(color="black",width=0.7) +
  geom_errorbar(aes(ymin=media-se,ymax=media+se),width=0.18) +
  geom_text(aes(label=letra,y=media+se+0.15*diff(range(resumen$media))),
            size=5) +
  scale_x_discrete(limits=orden_trat) +
  scale_y_continuous(labels=label_scientific()) +
  scale_fill_manual(values=colores) +
  theme_classic(base_size=14) +
  theme(legend.position="none",
        axis.text.x=element_text(angle=45,hjust=1,vjust=1))

# --- Límites ---
low_ylim <- c(0, max(resumen %>% filter(grepl("^180",treatment)) %>%
                       mutate(val=media+se) %>% pull(val))*1.25)
high_ylim <- c(min(resumen %>% filter(!grepl("^180",treatment)) %>%
                     mutate(val=media-se) %>% pull(val))*0.8,
               max(resumen %>% filter(!grepl("^180",treatment)) %>%
                     mutate(val=media+se) %>% pull(val))*1.15)

# --- Panel superior (con eje Y y sin eje X) ---
p_top <- base_plot +
  labs(y=expression(paste(L[pr]," (m s"^-1*" MPa"^-1*")"))) +
  coord_cartesian(ylim=high_ylim) +
  theme(axis.text.x=element_blank(),
        axis.title.x=element_blank(),
        plot.margin=margin(5,5,0,5))

# --- Panel inferior (sin eje Y, solo X) ---
labels_low <- resumen %>% filter(grepl("^180",treatment)) %>%
  mutate(label_media=scientific(media,digits=2))
p_bottom <- base_plot +
  coord_cartesian(ylim=low_ylim) +
  geom_text(data=labels_low,
            aes(label=label_media,y=media+se*1.1),
            size=4.2,vjust=-0.2) +
  labs(x="Tratamientos",y=NULL) +   # ← eje Y eliminado aquí
  theme(plot.margin=margin(0,5,5,5),
        axis.title.y=element_blank())

# --- Ensamble final (un solo título y eje Y) ---
final_plot <- p_top / p_bottom + 
  plot_layout(heights=c(2.2,1.3)) +
  plot_annotation(title=paste("Conductividad hidráulica radial de raíz (Lpr):",modelo))

print(final_plot)

# --- Guardar si se desea ---
# ggsave("Lpr_tratamientos_cortado_final.png", final_plot, width=9, height=7, dpi=300)


