source("code/00_function.R")

# Life expectancy in dtms  ------------------------------------------------

probs_all <- read_rds("intermediate/gam_smoothed_probability_boot.rds")

trans <- dtms(transient=c("N", "C"),
              absorbing="D",
              timestep=1/4,
              timescale=1:120) 

probs <- probs_all %>%
  mutate(age=age*4-299, # Multiply 4
         P=Cases/Tpop,
         across(c(status_start, status_end), ~case_when(.x==1 ~ "N",
                                                        .x==2 ~ "C", # cognitive decline
                                                        .x==3 ~ "D") %>% 
                  factor(levels=c("N", "C", "D"))),
         from=paste0(status_start, "_", age),
         to=if_else(status_end=="D", status_end, paste0(status_end, "_", age+1))) %>% # used 1, not 0.25
  select(bootid, country, sex, from, time=age, to, P=p) %>% 
  group_by(bootid, country, sex) %>% 
  nest()

probs$data <- map(probs$data, function(.x) {
  class(.x) <- c("dtms_probs", "data.frame")
  return(.x)  
})

probs <- probs %>% 
  mutate(t=map(.x=data, .f=~dtms_matrix(dtms=trans,
                                        probs=.x)))

probs$t <- map(probs$t, function(.x) {
  .x[is.nan(.x)] = 0
  return(.x)  
})

S <- probs_all %>% 
  filter(age==75) %>% 
  distinct(bootid, country, sex, status_start, .keep_all=TRUE) %>% 
  mutate(total=sum(Tpop), .by=c(bootid, country, sex)) %>% 
  mutate(status_start=case_when(status_start==1 ~ "N",
                                status_start==2 ~ "C"),
         age=age*4-299,
         prob=Tpop/total) %>% 
  pivot_wider(id_cols=c(bootid, country, sex),
              names_from=status_start,
              values_from=prob) %>% 
  rename_with(~paste0(.x, "_1"), c("N", "C")) %>% 
  group_by(bootid, country, sex) %>% 
  nest() %>% 
  mutate(data=map(.x=data, .f=~as.numeric(.x)))

S$data <- map(S$data, 
              function(.x){names(.x) <- c("N_1", "C_1")
              return(.x)})

ledata <- probs %>% 
  select(-data) %>% 
  left_join(S, by=c("bootid", "country", "sex")) %>% 
  ungroup() %>% 
  mutate(expectancy=map2(.x=t, .y=data, 
                         .f=~dtms_expectancy(dtms=trans,
                                             matrix=.x,
                                             start_distr=.y) %>% 
                           as_tibble() %>% 
                           mutate(basestate=c("N", "C", "all"))
  )) %>% 
  unnest(expectancy) %>% 
  select(-c(t, data)) %>% 
  pivot_longer(cols=c(N, C, TOTAL),
               names_to="statetime") %>% 
  mutate(statetime=factor(statetime,
                          levels=c("N", "C", "TOTAL"),
                          labels=c("No dementia", "Dementia", "Total")),
         basestate=factor(basestate,
                          levels=c("N", "C", "all"),
                          labels=c("No dementia", "Dementia", "Total"))) %>% 
  write_rds("intermediate/le_dementia_statetime_boottable.rds") %>%  
  {.->>restore2} %>% 
  filter(bootid==0) %>% 
  left_join(restore2 %>% 
              filter(bootid!=0) %>% 
              group_by(country, sex, statetime) %>% 
              summarise(conf.low=quantile(value, probs=0.025),
                        conf.high=quantile(value, probs=0.975)),
            by=c("country", "sex", "statetime")) %>% 
  select(-bootid)

ledata <- read_rds("intermediate/le_dementia_statetime_boottable.rds") %>%
  {.->>restore2} %>% 
  filter(bootid==0) %>% 
  left_join(restore2 %>% 
              filter(bootid!=0) %>% 
              group_by(country, sex, statetime, basestate) %>% 
              summarise(conf.low=quantile(value, probs=0.025),
                        conf.high=quantile(value, probs=0.975)),
            by=c("country", "sex", "statetime", "basestate")) %>% 
  select(-bootid)

ledata %>% 
  stylable()

diftable <- restore2 %>% 
  pivot_wider(id_cols=c(bootid, sex, basestate, statetime),
              names_from=country,
              values_from=value) %>% 
  mutate(dif=japan-sweden) %>% 
  {.->> boottable_le} %>% 
  filter(bootid==0) %>% 
  select(-c(bootid, japan, sweden)) %>% 
  left_join(boottable_le %>% 
              filter(bootid!=0) %>% 
              group_by(sex, basestate, statetime) %>% 
              summarise(conf.low=quantile(dif, probs = 0.025),
                        conf.high=quantile(dif, probs = 0.975)),
            by=c("sex", "basestate", "statetime")) %>% 
  mutate(dif=paste0(round2(dif, d=1) %>% 
                      sprintf("%.1f", .),
                    " (",
                    round2(conf.low, d=1) %>% 
                      sprintf("%.1f", .),
                    ", ",
                    round2(conf.high, d=1) %>% 
                      sprintf("%.1f", .),
                    ")")) %>% 
  select(-c(conf.low, conf.high))

diftable %>% 
  stylable()

theme_set(theme_bw() +
            theme(title =element_text(size=12),
                  axis.title.x = element_text(colour = "black", size = 15),
                  axis.title.y = element_text(colour = "black", size = 15),
                  axis.text.x = element_text(colour = "black", size = 15, vjust = 0.5, hjust = 0.5, angle = 0),
                  axis.text.y = element_text(colour = "black", size = 15, hjust = 1),
                  axis.line = element_line(colour = "black", linewidth = rel(1)),
                  strip.text = element_text(size = 12, colour = "black"),
                  strip.background=element_blank(),
                  legend.position = "bottom",
                  legend.text = element_text(colour = "black", size = 12),
                  legend.background = element_blank(),
                  legend.box.background = element_blank(),
                  legend.axis.line = element_blank(),
                  panel.border = element_blank(),
                  panel.background = element_rect(fill='transparent'),
                  plot.background = element_rect(fill='transparent', color=NA),
                  plot.margin = unit(c(0.2,0.2,0.2,0.45), "cm")))

table4fig <- ledata %>% 
  filter(statetime!="Total") %>% 
  filter(basestate=="Total") %>% 
  mutate(sex=factor(sex, levels=c("women", "men"), labels=c("Women", "Men")))

fig_combine <- ggplot(data=table4fig, aes(x=sex, y=value, group=country, fill=statetime)) +
  geom_bar(data=table4fig %>% filter(country=="japan"), aes(x=as.numeric(sex)-0.2), position="stack", stat="identity", alpha=0.5, width=0.2, colour = "black", linewidth=0.03) +
  geom_text(data=table4fig %>% filter(country=="japan"), aes(x=as.numeric(sex)-0.2, label = round2(value, 1) %>% sprintf("%.*f", 1, .)), 
            size = 5, hjust = 0.5, position = position_stack(vjust = 0.5), stat="identity") +
  geom_bar(data=table4fig %>% filter(country=="sweden"), aes(x=as.numeric(sex)+0.2), position="stack", stat="identity", alpha=0.5, width=0.2, colour = "black", linewidth=0.03) +
  geom_text(data=table4fig %>% filter(country=="sweden") %>% mutate(pos_y=if_else(statetime=="Dementia", value+2.2, value)), aes(x=as.numeric(sex)+0.2, y=pos_y, label = round2(value, 1) %>% sprintf("%.*f", 1, .)), 
            size = 5, hjust = 0.5, position = position_stack(vjust = 0.5), stat="identity") +
  coord_flip(xlim = c(0.7, 2.3),    # set the x limits
             ylim = c(0, 16),  # set the y limits
             clip = 'off')+
  scale_y_continuous(
    # limits=c(0, 16), 
    expand = c(0,0),
    breaks = seq(0, 16, 2))+
  scale_x_continuous(breaks = seq(1, 2),
                     # limits=c(0.6, 4.4),
                     labels = c("Women                ", "Men                 "))+
  scale_fill_manual(values = c("No dementia"="#4285F4", "Dementia"="#DB4437"),
                    labels=c("No dementia", "Dementia"))+
  labs(y="Remaining life expectancy at age 75", x=NULL, fill=NULL, color=NULL, linetype=NULL, svg=NULL) +
  annotate("text", label="Japan", x = c(0.8, 1.8), y = -3, size=5, hjust=0) +
  annotate("text", label="Sweden", x = c(1.2, 2.2), y = -3, size=5, hjust=0) +
  theme(
    panel.grid.minor.y = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.ticks.y=element_blank(),
    legend.position="none",
    strip.text = element_text(size = 14, colour = "black"),
    plot.margin = unit(c(0.2,0.45,0.2,0.45), "cm"))

probs_all <- read_rds("intermediate/gam_smoothed_probability_boot.rds")

age_list <- seq(75, 120 ,0.25)

combinedata <- tibble()

for (i in 101:1){
  
  trans <- dtms(transient=c("N", "C"),
                absorbing="D",
                timestep=1/4,
                timescale=1:(120-i+1)) 
  
  probs <- probs_all %>%
    filter(bootid==0) %>% 
    filter(age >= age_list[[i]]) %>% 
    mutate(age=age*4-(298+i), # Multiply 4
           P=Cases/Tpop,
           se=sqrt(P*(1-P)/Tpop),
           across(c(status_start, status_end), ~case_when(.x==1 ~ "N",
                                                          .x==2 ~ "C", # cognitive decline
                                                          .x==3 ~ "D") %>% 
                    factor(levels=c("N", "C", "D"))),
           from=paste0(status_start, "_", age),
           to=if_else(status_end=="D", status_end, paste0(status_end, "_", age+1))) %>% # used 1, not 0.25
    select(country, sex, from, time=age, to, P) %>% 
    group_by(country, sex) %>% 
    nest()
  
  class(probs$data[[1]]) <- class(probs$data[[2]]) <- class(probs$data[[3]]) <- class(probs$data[[4]]) <- 
    c("dtms_probs", "data.frame")
  
  probs <- probs %>% 
    mutate(t=map(.x=data, .f=~dtms_matrix(dtms=trans,
                                          probs=.x)))
  
  probs$t <- map(probs$t, function(.x) {
    .x[is.nan(.x)] = 0
    return(.x)  
  })
  
  S <- probs_all %>% 
    filter(bootid==0) %>% 
    filter(age==age_list[[i]]) %>% 
    distinct(country, sex, status_start, .keep_all=TRUE) %>% 
    mutate(total=sum(Tpop), .by=c(country, sex)) %>% 
    mutate(status_start=case_when(status_start==1 ~ "N",
                                  status_start==2 ~ "C"),
           age=age*4-(298+i),
           prob=Tpop/total) %>% 
    pivot_wider(id_cols=c(bootid, country, sex),
                names_from=status_start,
                values_from=prob) %>% 
    rename_with(~paste0(.x, "_1"), c("N", "C")) %>% 
    select(-c(bootid)) %>% 
    group_by(country, sex) %>% 
    nest() %>% 
    mutate(data=map(.x=data, .f=~as.numeric(.x)))
  
  names(S$data[[1]]) <- names(S$data[[2]]) <- names(S$data[[3]]) <- names(S$data[[4]]) <- 
    c("N_1", "C_1")
  
  combinedata <- combinedata %>% 
    bind_rows(probs %>% 
                select(-data) %>% 
                left_join(S) %>% 
                mutate(start_age=i*0.25+74.75))
  
}

theme_set(theme_bw() +
            theme(title =element_text(size=12),
                  axis.title.x = element_text(colour = "black", size = 14),
                  axis.title.y = element_text(colour = "black", size = 14),
                  axis.text.x = element_text(colour = "black", size = 12, vjust = 0.5, hjust = 0.5, angle = 0),
                  axis.text.y = element_text(colour = "black", size = 12, hjust = 1),
                  axis.line = element_line(colour = "black", linewidth = rel(1)),
                  strip.text = element_text(size = 12, colour = "black"),
                  strip.background=element_blank(),
                  legend.position = "bottom",
                  legend.text = element_text(colour = "black", size = 12),
                  legend.background = element_blank(),
                  legend.box.background = element_blank(),
                  legend.axis.line = element_blank(),
                  panel.border = element_blank(),
                  panel.background = element_rect(fill='transparent'),
                  plot.background = element_rect(fill='transparent', color=NA),
                  plot.margin = unit(c(0.2,0.2,0.2,0.45), "cm")))


table4fig_total75_100 <- combinedata %>% 
  mutate(expectancy=map2(.x=t, .y=data, 
                         .f=~dtms_expectancy(dtms=trans,
                                             matrix=.x,
                                             start_distr=.y) %>% 
                           as_tibble() %>% 
                           slice(3))) %>% 
  unnest(expectancy) %>% 
  select(-c(t, data)) %>% 
  pivot_longer(cols=c(N, C),
               names_to="statetime") %>% 
  mutate(statetime=factor(statetime,
                          levels=c("N", "C"),
                          labels=c("No dementia", "Dementia")),
         prop=value/TOTAL)

fig_share <- table4fig_total75_100 %>%
  mutate(prop=prop*100,
         sex=factor(sex,
                    levels=c("men", "women"),
                    labels=c("Men", "Women")),
         country=factor(country, levels=c("sweden", "japan"),
                        labels=c("Sweden", "Japan"))) %>%
  ggplot(data=., aes(y=prop, x=start_age, fill=statetime)) +
  geom_col(aes(color=statetime), position="stack", alpha=0.5, width=0.25, linewidth=0) +
  labs(y="Proportion, %", x="Age", fill=NULL) +
  scale_fill_manual(values = c("No dementia"="#4285F4", "Dementia"="#DB4437"),
                    labels=c("No dementia", "Dementia"))+
  scale_color_manual(values = c("No dementia"="#4285F4", "Dementia"="#DB4437"),
                     labels=c("No dementia", "Dementia"))+
  scale_y_continuous(breaks=seq(0, 100, 20), 
                     minor_breaks = seq(0, 100, 5), 
                     limits = c(0, 100.1), expand = c(0,0)) +
  scale_x_continuous(breaks=seq(75, 100, 5),
                     minor_breaks = seq(75, 100, 1),
                     limits = c(74, 101), 
                     expand = c(0,0)) +
  theme_bw() +
  theme(axis.title.x = element_text(colour = "black", size = 14),
        axis.title.y = element_text(colour = "black", size = 14),
        axis.text = element_text(colour = "black", size = 12, vjust = 0.5, hjust = 0.5, angle = 0),
        strip.text = element_text(colour = "black", size = 14, hjust=0.5),
        strip.background = element_rect(colour=NA, fill=NA),
        panel.border = element_blank(),
        legend.position = "bottom", 
        legend.text = element_text(colour = "black", size = 12),
        legend.title = element_text(colour = "black", size = 12),
        plot.margin = unit(c(0.2, 0.2, 0.2, 0.2), "cm")) +
  guides(color = "none")+
  annotate("segment", x=-Inf, xend=Inf, y=-Inf, yend=-Inf)+
  annotate("segment", x=-Inf, xend=-Inf, y=-Inf, yend=Inf)+
  facet_grid2(sex~country,scales = "free", independent = "all")

fig2 <- fig_combine+free(fig_share, type = "label")+
  plot_layout(guides = 'collect', widths = c(1.0, 1)) & plot_annotation(tag_levels = "A") 

ggsave(filename = "output/fig2_le.pdf", plot=fig2, width=12, height = 6)

# Life expectancy in individuals with and without dementia at age 75 and 85

library(patchwork)
table4fig75_85 <- combinedata %>% 
  filter(start_age %in% c(75, 85)) %>%
  mutate(expectancy=map2(.x=t, .y=data, 
                         .f=~dtms_expectancy(dtms=trans,
                                             matrix=.x,
                                             start_distr=.y) %>% 
                           as_tibble() |> 
                           mutate(startstate=c("No dementia", "Dementia", "Total")))) %>% 
  unnest(expectancy) %>% 
  select(-c(t, data)) %>% 
  pivot_longer(cols=c(N, C),
               names_to="statetime") %>% 
  mutate(statetime=factor(statetime,
                          levels=c("N", "C"),
                          labels=c("No dementia", "Dementia")),
         startstate=factor(startstate,
                           levels=c("Total", "No dementia", "Dementia"),
                           labels=c("Total", "Without dementia", "With dementia")),
         prop=value/TOTAL,
         sex=factor(sex, levels=c("women", "men"), labels=c("Women", "Men"))) |> 
  filter(!(startstate=="With dementia" & statetime=="No dementia")) |> 
  filter(!(startstate=="Total" & start_age==75))
# Figure for age 75
table4fig75 <- table4fig75_85 %>% filter(start_age == 75)

fig_75 <- ggplot(data=table4fig75, aes(x=sex, y=value, group=country, fill=statetime)) +
  geom_bar(data=table4fig75 %>% filter(country=="japan"), aes(x=as.numeric(sex)-0.2), position="stack", stat="identity", alpha=0.5, width=0.2, colour = "black", linewidth=0.03) +
  geom_text(data=table4fig75 %>% filter(country=="japan"), aes(x=as.numeric(sex)-0.2, label = round2(value, 1) %>% sprintf("%.*f", 1, .)), 
            size = 5, hjust = 0.5, position = position_stack(vjust = 0.5), stat="identity") +
  geom_bar(data=table4fig75 %>% filter(country=="sweden"), aes(x=as.numeric(sex)+0.2), position="stack", stat="identity", alpha=0.5, width=0.2, colour = "black", linewidth=0.03) +
  geom_text(data=table4fig75 %>% filter(country=="sweden") %>% mutate(pos_y=if_else(statetime=="Dementia" & startstate!="With dementia", value+2.2, value)), aes(x=as.numeric(sex)+0.2, y=pos_y, label = round2(value, 1) %>% sprintf("%.*f", 1, .)), 
            size = 5, hjust = 0.5, position = position_stack(vjust = 0.5), stat="identity") +
  coord_flip(xlim = c(0.7, 2.3), ylim = c(0, 16), clip = 'off') +
  facet_grid2(startstate ~ ., scales = "free", independent = "all") +
  scale_y_continuous(
    # limits=c(0, 16), 
    expand = c(0,0), breaks = seq(0, 16, 2)) +
  scale_x_continuous(breaks = seq(1, 2),
                     labels = c("Women                ", "Men                 ")) +
  scale_fill_manual(values = c("No dementia"="#4285F4", "Dementia"="#DB4437"),
                    labels=c("No dementia", "Dementia")) +
  labs(y="Remaining life expectancy at age 75", x=NULL, fill=NULL) +
  annotate("text", label="Japan", x = c(0.8, 1.8), y = -3, size=5, hjust=0) +
  annotate("text", label="Sweden", x = c(1.2, 2.2), y = -3, size=5, hjust=0) +
  theme(
    panel.grid.minor.y = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.ticks.y=element_blank(),
    strip.text = element_text(size = 14, colour = "black"),
    plot.margin = unit(c(0.2,0.45,0.2,0.45), "cm")) +
  annotate("segment", x=-Inf, xend=Inf, y=-Inf, yend=-Inf) +
  annotate("segment", x=-Inf, xend=-Inf, y=-Inf, yend=Inf)

# Figure for age 85
table4fig85 <- table4fig75_85 %>% filter(start_age == 85)

fig_85 <- ggplot(data=table4fig85, aes(x=sex, y=value, group=country, fill=statetime)) +
  geom_bar(data=table4fig85 %>% filter(country=="japan"), aes(x=as.numeric(sex)-0.2), position="stack", stat="identity", alpha=0.5, width=0.2, colour = "black", linewidth=0.03) +
  geom_text(data=table4fig85 %>% filter(country=="japan"), aes(x=as.numeric(sex)-0.2, label = round2(value, 1) %>% sprintf("%.*f", 1, .)), 
            size = 5, hjust = 0.5, position = position_stack(vjust = 0.5), stat="identity") +
  geom_bar(data=table4fig85 %>% filter(country=="sweden"), aes(x=as.numeric(sex)+0.2), position="stack", stat="identity", alpha=0.5, width=0.2, colour = "black", linewidth=0.03) +
  geom_text(data=table4fig85 %>% filter(country=="sweden") %>% mutate(pos_y=if_else(statetime=="Dementia" & startstate!="With dementia", value+1.5, value)), aes(x=as.numeric(sex)+0.2, y=pos_y, label = round2(value, 1) %>% sprintf("%.*f", 1, .)), 
            size = 5, hjust = 0.5, position = position_stack(vjust = 0.5), stat="identity") +
  coord_flip(xlim = c(0.7, 2.3), 
             ylim = c(0, 10),
             clip = 'off') +
  facet_grid2(startstate ~ ., scales = "free", independent = "all") +
  scale_y_continuous(
    # limits=c(0, 10), 
    expand = c(0,0), breaks = seq(0, 10, 2)) +
  scale_x_continuous(breaks = seq(1, 2),
                     labels = c("Women                 ", "Men                 ")) +
  scale_fill_manual(values = c("No dementia"="#4285F4", "Dementia"="#DB4437"),
                    labels=c("No dementia", "Dementia")) +
  labs(y="Remaining life expectancy at age 85", x=NULL, fill=NULL) +
  annotate("text", label="Japan", x = c(0.8, 1.8), y = -2, size=5, hjust=0) +
  annotate("text", label="Sweden", x = c(1.2, 2.2), y = -2, size=5, hjust=0) +
  theme(
    panel.grid.minor.y = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.ticks.y=element_blank(),
    strip.text = element_text(size = 14, colour = "black"),
    plot.margin = unit(c(0.2,0.45,0.2,0.45), "cm")) +
  annotate("segment", x=-Inf, xend=Inf, y=-Inf, yend=-Inf) +
  annotate("segment", x=-Inf, xend=-Inf, y=-Inf, yend=Inf)

# Combine with patchwork
fig_75_85_combined <- (plot_spacer() + fig_75 + plot_layout(heights = c(1,2))) / fig_85 + 
  plot_layout(ncol = 2, guides = "collect") & 
  theme(legend.position = "bottom")

# ggpreview(plot = fig_75_85_combined,
#           width = 14,
#           height = 8)
ggsave(filename = "output/supfig4_75_85_combined.svg",
       plot = fig_75_85_combined,
       width = 14,
       height = 8)


# Restricting to population at Stockholm   --------------------------------

bootdata_aggregated <- read_rds("intermediate/aggregtedData_dementia_boot_sweden_stockholm.rds") %>% 
  mutate(country="stockholm") %>% 
  bind_rows(read_rds("intermediate/aggregtedData_dementia_boot_bothcountry.rds") %>% 
              filter(country=="sweden"))

fit.dat_all <-
  bootdata_aggregated %>%
  group_by(bootid, country, sex, status_start, status_end) %>%
  nest() %>% 
  mutate(data=future_map(.x=data, .f=~mutate(.x, pred_p = predict(
    gam(data=.x, Cases ~ s(age, bs="ps") + offset(log(Tpop)), 
        family = poisson(), weights = weight_c))))) %>%
  unnest(data)|> 
  mutate(pred_p=exp(pred_p)/Tpop) |> 
  ungroup()

fitStay_all <- 
  fit.dat_all %>% 
  filter(status_start != status_end) %>% 
  group_by(bootid, sex, age, country, status_start) %>% 
  summarise(fitStay_med = 1-sum(as.vector(pred_p))) %>% 
  mutate(status_end = status_start)

fitfinal_all <- 
  fit.dat_all %>% 
  full_join(fitStay_all, by=c("bootid", "age", "sex", "country", "status_start", "status_end")) %>% # No match should happen
  arrange(bootid, age, status_start, status_end) %>% 
  mutate(pred_p = if_else(is.na(fitStay_med), pred_p, fitStay_med)) %>% 
  ungroup() %>% 
  rename(p=pred_p, obs_p=p) %>%
  write_rds("intermediate/gam_smoothed_probability_boot_sweden_stockholm.rds")

probs_all <- read_rds("intermediate/gam_smoothed_probability_boot_sweden_stockholm.rds")

trans <- dtms(transient=c("N", "C"),
              absorbing="D",
              timestep=1/4,
              timescale=1:120) 

probs <- probs_all %>%
  mutate(age=age*4-299, # Multiply 4
         P=Cases/Tpop,
         across(c(status_start, status_end), ~case_when(.x==1 ~ "N",
                                                        .x==2 ~ "C", # cognitive decline
                                                        .x==3 ~ "D") %>% 
                  factor(levels=c("N", "C", "D"))),
         from=paste0(status_start, "_", age),
         to=if_else(status_end=="D", status_end, paste0(status_end, "_", age+1))) %>% # used 1, not 0.25
  select(bootid, country, sex, from, time=age, to, P=p) %>% 
  group_by(bootid, country, sex) %>% 
  nest()

probs$data <- map(probs$data, function(.x) {
  class(.x) <- c("dtms_probs", "data.frame")
  return(.x)  
})

probs <- probs %>% 
  mutate(t=map(.x=data, .f=~dtms_matrix(dtms=trans,
                                        probs=.x)))

probs$t <- map(probs$t, function(.x) {
  .x[is.nan(.x)] = 0
  return(.x)  
})

S <- probs_all %>% 
  filter(age==75) %>% 
  distinct(bootid, country, sex, status_start, .keep_all=TRUE) %>% 
  mutate(total=sum(Tpop), .by=c(bootid, country, sex)) %>% 
  mutate(status_start=case_when(status_start==1 ~ "N",
                                status_start==2 ~ "C"),
         age=age*4-299,
         prob=Tpop/total) %>% 
  pivot_wider(id_cols=c(bootid, country, sex),
              names_from=status_start,
              values_from=prob) %>% 
  rename_with(~paste0(.x, "_1"), c("N", "C")) %>% 
  group_by(bootid, country, sex) %>% 
  nest() %>% 
  mutate(data=map(.x=data, .f=~as.numeric(.x)))

S$data <- map(S$data, 
              function(.x){names(.x) <- c("N_1", "C_1")
              return(.x)})


ledata <- probs %>% 
  select(-data) %>% 
  left_join(S, by=c("bootid", "country", "sex")) %>% 
  ungroup() %>% 
  mutate(expectancy=map2(.x=t, .y=data, 
                         .f=~dtms_expectancy(dtms=trans,
                                             matrix=.x,
                                             start_distr=.y) %>% 
                           as_tibble() %>% 
                           slice(3))) %>% 
  unnest(expectancy) %>% 
  select(-c(t, data)) %>% 
  pivot_longer(cols=c(N, C, TOTAL),
               names_to="statetime") %>% 
  mutate(statetime=factor(statetime,
                          levels=c("N", "C", "TOTAL"),
                          labels=c("No dementia", "Dementia", "Total"))) %>% 
  {.->>restore2} %>% 
  filter(bootid==0) %>% 
  left_join(restore2 %>% 
              filter(bootid!=0) %>% 
              group_by(country, sex, statetime) %>% 
              summarise(conf.low=quantile(value, probs=0.025),
                        conf.high=quantile(value, probs=0.975)),
            by=c("country", "sex", "statetime")) %>% 
  select(-bootid)

ledata %>% 
  stylable()

theme_set(theme_bw() +
            theme(title =element_text(size=12),
                  axis.title.x = element_text(colour = "black", size = 12),
                  axis.title.y = element_text(colour = "black", size = 12),
                  axis.text.x = element_text(colour = "black", size = 10, vjust = 0.5, hjust = 0.5, angle = 0),
                  axis.text.y = element_text(colour = "black", size = 10, hjust = 1),
                  axis.line = element_line(colour = "black", linewidth = rel(1)),
                  strip.text = element_text(size = 12, colour = "black"),
                  strip.background=element_blank(),
                  legend.position = "bottom",
                  legend.text = element_text(colour = "black", size = 12),
                  legend.background = element_blank(),
                  legend.box.background = element_blank(),
                  legend.axis.line = element_blank(),
                  panel.border = element_blank(),
                  panel.background = element_rect(fill='transparent'),
                  plot.background = element_rect(fill='transparent', color=NA),
                  plot.margin = unit(c(0.2,0.2,0.2,0.45), "cm")))

table4fig <- ledata %>% 
  filter(statetime!="Total") %>% 
  mutate(sex=factor(sex, levels=c("women", "men"), labels=c("Women", "Men")))

fig_combine <- ggplot(data=table4fig, aes(x=sex, y=value, group=country, fill=statetime)) +
  geom_bar(data=table4fig %>% filter(country=="stockholm"), aes(x=as.numeric(sex)-0.2), position="stack", stat="identity", width=0.2, colour = "black", linewidth=0.03, alpha=0.5) +
  geom_bar(data=table4fig %>% filter(country=="sweden"), aes(x=as.numeric(sex)+0.2), position="stack", stat="identity", width=0.2, colour = "black", linewidth=0.03, alpha=0.5) +
  coord_flip(xlim = c(0.7, 2.3),    
             ylim = c(0, 16),  
             clip = 'off')+
  scale_y_continuous(
    expand = c(0,0),
    breaks = seq(0, 16, 2))+
  scale_x_continuous(breaks = seq(1, 2),
                     labels = c("Women                ", "Men                  "))+
  scale_fill_manual(values = c("No dementia"="#4285F4", "Dementia"="#DB4437"),
                    labels=c("No dementia", "Dementia"))+
  labs(y="Remaining life expectancy", x=NULL, fill=NULL, color=NULL, linetype=NULL, svg=NULL) +
  annotate("text", label="Stockholm", x = c(0.8, 1.8), y = -3.1, size=3.5, hjust=0) +
  annotate("text", label="Sweden", x = c(1.2, 2.2), y = -2.5, size=3.5, hjust=0) +
  theme(
    panel.grid.minor.y = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.ticks.y=element_blank(),
    axis.text = element_text(colour = "black", size = 8, vjust = 0.5, hjust = 1, angle = 0),
    strip.text = element_text(size = 12, colour = "black"),
    plot.margin = unit(c(0.2,0.45,0.2,0.45), "cm"))

ggsave(filename = "output/supfig5_le_dementia_country_statetime_stockholm.pdf", plot=fig_combine, width=5, height = 3.5)

# Comparison with Human Mortality database --------------------------------

total_LE <- table4fig_total75_100 |>
  rename(age=start_age, total=TOTAL) %>% 
  filter(between(age, 75, 100))

lifetable <- read_table("hmd/lifetable_men_jpn_1x1.txt") |>
  mutate(sex="men") |>
  bind_rows(read_table("hmd/lifetable_women_jpn_1x1.txt") |>
              mutate(sex="women")) |>
  mutate(country="japan") |>
  bind_rows(read_table("hmd/lifetable_men_swe_1x1.txt") |>
              mutate(sex="men") |>
              bind_rows(read_table("hmd/lifetable_women_swe_1x1.txt") |>
                          mutate(sex="women")) |>
              mutate(country="sweden")) |>
  rename(year=Year, age=Age) |>
  filter(between(year, 2017, 2019)) |>
  mutate(age=if_else(age=="110+", 110, as.numeric(age))) |>
  filter(between(age, 75, 100)) |>
  summarise(ex=mean(ex), .by=c(age, sex, country))

fig_lecomparison <- total_LE |>
  select(age, sex, le=total, country) |>
  mutate(group=if_else(country=="japan", "LIFE", "AHC")) |>
  bind_rows(lifetable |>
              select(age, sex, le=ex, country) |>
              mutate(group="Human Mortality Database")) %>%
  mutate(group=factor(group, levels=c("AHC", "LIFE", "Human Mortality Database")),
         sex=factor(sex,
                    levels=c("men", "women"),
                    labels=c("Men", "Women")),
         country=factor(country, levels=c("sweden", "japan"),
                        labels=c("Sweden", "Japan"))) %>%
  ggplot(data=., aes(y=le, x=age, group=group, color=group)) +
  geom_line() +
  scale_y_continuous(limits=c(0, 16), breaks = seq(0, 16, 1), expand = c(0,0)) +
  scale_x_continuous(breaks = seq(75, 100, 5), expand = c(0,0)) +
  scale_color_manual(values = c("AHC"="#005293", "LIFE"="#BC002D", "Human Mortality Database"="black")) +
  labs(y="Total life expectancy", x="Age", group=NULL, color=NULL)+
  annotate("segment", x=-Inf, xend=Inf, y=-Inf, yend=-Inf)+
  annotate("segment", x=-Inf, xend=-Inf, y=-Inf, yend=Inf)+
  facet_grid2(sex~country, scales = "free", independent = "all")
ggsave(filename = "output/supfig6_le_dementia_comparison.pdf", plot=fig_lecomparison, width=8, height = 8)

diftable <- total_LE |>
  select(age, sex, le=total, country) |>
  distinct(country, sex, age, .keep_all=TRUE) %>% 
  mutate(group=if_else(country=="Japan", "LIFE", "AHC")) |>
  left_join(lifetable |>
              select(age, sex, le_hmd=ex, country),
            by=c("age", "sex", "country")) |>
  drop_na(le_hmd) %>%
  mutate(dif=le-le_hmd)

# minimum and maximum difference  

min(abs(diftable$dif))
max(abs(diftable$dif))
