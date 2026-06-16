source("code/00_function.R")

# Transition --------------------------------------------------------------

bootdata_aggregated <- read_rds("intermediate/aggregtedData_dementia_boot_bothcountry.rds") 

fit.dat_all <-
  bootdata_aggregated %>%
  group_by(bootid, country, sex, status_start, status_end) %>%
  nest() %>% 
  mutate(data=map(.x=data, .f=~mutate(.x, pred_p = predict(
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
  write_rds("intermediate/gam_smoothed_probability_boot.rds")

fig_combine <- read_rds("intermediate/gam_smoothed_probability_boot.rds") %>% 
  {. ->> restore} %>% 
  filter(bootid==0) %>% 
  left_join(
    restore %>% 
      filter(bootid!=0) %>% 
      group_by(sex, age, country, status_start, status_end) %>% 
      summarise(conf.low=quantile(p, probs=0.025),
                conf.high=quantile(p, probs=0.975)),
    by=c("sex", "age", "country", "status_start", "status_end")) %>% 
  select(-bootid) %>% 
  mutate(across(c(p, conf.low, conf.high), ~.x*100)) %>% 
  mutate(sex=factor(sex,
                    levels=c("men", "women"),
                    labels=c("Men", "Women")),
         country=factor(country, levels=c("sweden", "japan"), labels=c("Sweden", "Japan")),
         group=case_when(status_start==status_end ~ "Remaining in state",
                         status_end==3 ~ "Death",
                         status_start==1 ~ "Dementia diagnosis") %>%
           factor(levels=c("Dementia diagnosis", "Death", "Remaining in state")),
         status_start=factor(status_start),
         conf.low=case_when(conf.low<0 & group!="Remaining in state" ~ 0,
                            conf.low<40 & group=="Remaining in state" ~ 40,
                            TRUE ~ conf.low),
         conf.high=case_when(group=="Death" & conf.high>40 ~ 40, 
                             group=="Dementia diagnosis" & conf.high>8 ~ 8,
                             TRUE ~ conf.high)) %>%
  {. ->> forlook} %>%
  ggplot(data=., aes(y=p, x=age, group=paste0(status_start, country), linetype=country)) +
  geom_line(aes(y=p, color=status_start), linewidth=0.5, alpha=1) +
  geom_ribbon(aes(ymin=conf.low, ymax=conf.high, fill=status_start), alpha=0.2) +
  scale_x_continuous(breaks = seq(75, 100, 5), limits=c(75, 100), expand = c(0,0),
                     minor_breaks = NULL)+
  scale_fill_manual(values = c("1"="#4285F4", "2"="#DB4437"),
                    labels = c("No dementia", "Dementia")) +
  scale_color_manual(values = c("1"="#4285F4", "2"="#DB4437"),
                     labels = c("No dementia", "Dementia")) +
  labs(y="Transition probability, %", x="Age", fill="From", color="From", linetype="Country")+
  facet_grid2(sex~group, scales = "free", independent = "all") +
  scale_y_facet(
    group %in% c("Dementia diagnosis"), limits = c(0, 8), breaks = seq(0, 8, 1), expand = c(0,0)
  ) +
  scale_y_facet(
    group %in% c("Death"), limits = c(0, 40), breaks = seq(0, 40, 10), expand = c(0,0)
  )+
  scale_y_facet(
    group %in% c("Remaining in state"), limits = c(40, 100), breaks = seq(40, 100, 10), expand = c(0,0)
  )+
  annotate("segment", x=-Inf, xend=Inf, y=-Inf, yend=-Inf)+
  annotate("segment", x=-Inf, xend=-Inf, y=-Inf, yend=Inf) +
  theme_bw() +
  theme(title =element_text(size=12),
        axis.title.x = element_text(colour = "black", size = 12),
        axis.title.y = element_text(colour = "black", size = 12),
        axis.text.x = element_text(colour = "black", size = 10, vjust = 0.5, hjust = 0.5, angle = 0),
        axis.text.y = element_text(colour = "black", size = 10, hjust = 1),
        axis.line = element_line(colour = "black", linewidth = rel(1)),
        strip.text = element_text(size = 12, colour = "black"),
        strip.background=element_blank(),
        legend.position = c(0.01, 0.99),  
        legend.justification = c(0, 1),
        legend.background = element_rect(fill = "white", color = "white", linewidth = 0),
        legend.text = element_text(colour = "black", size = 9),
        legend.title = element_text(colour = "black", size = 10),
        legend.box = "horizontal",  
        legend.spacing.x = unit(-0.2, "cm"),
        legend.box.background = element_blank(),
        legend.axis.line = element_blank(),
        panel.border = element_blank(),
        panel.background = element_rect(fill='transparent'),
        plot.background = element_rect(fill='transparent', color=NA),
        plot.margin = unit(c(0.2,0.2,0.2,0.45), "cm"))

# ggpreview(plot=fig_combine, width=8, height = 6)
ggsave(filename = "output/supfig2_smooth_probability_dementia_country.svg", plot=fig_combine, width=8, height = 6)

fig_combine <-
  read_rds("intermediate/aggregtedData_dementia_boot_bothcountry.rds") %>%
  filter(bootid==0) |> 
  ungroup() %>%
  mutate(sex=factor(sex,
                    levels=c("men", "women"),
                    labels=c("Men", "Women")),
         country=factor(country, levels=c("sweden", "japan"), labels=c("Sweden", "Japan")),
         group=case_when(status_start==status_end ~ "Remaining in state",
                         status_end==3 ~ "Death",
                         status_start==1 ~ "Dementia diagnosis") %>%
           factor(levels=c("Dementia diagnosis", "Death", "Remaining in state")),
         status_start=factor(status_start),
         p=p*100) %>%
  {. ->> forlook} %>%
  ggplot(data=., aes(y=p, x=age, group=paste0(status_start, country), linetype=country)) +
  geom_line(aes(color=status_start), linewidth=0.5) +
  scale_x_continuous(breaks = seq(75, 105, 5), expand = c(0,0),
                     minor_breaks = NULL)+
  scale_fill_manual(values = c("1"="#4285F4", "2"="#DB4437"),
                    labels = c("No dementia", "Dementia")) +
  scale_color_manual(values = c("1"="#4285F4", "2"="#DB4437"),
                     labels = c("No dementia", "Dementia")) +
  labs(y="Transition probability, %", x="Age", fill="From", color="From", linetype="Country")+
  facet_grid2(sex~group, scales = "free", independent = "all") +
  scale_y_facet(
    group %in% c("Dementia diagnosis"), limits = c(0, 10), breaks = seq(0, 10, 1), expand = c(0,0)
  ) +
  scale_y_facet(
    group %in% c("Death"), limits = c(0, 100), breaks = seq(0, 100, 20), expand = c(0,0)
  )+
  scale_y_facet(
    group %in% c("Remaining in state"), limits = c(0, 100), breaks = seq(0, 100, 20), expand = c(0,0)
  )+
  annotate("segment", x=-Inf, xend=Inf, y=-Inf, yend=-Inf)+
  annotate("segment", x=-Inf, xend=-Inf, y=-Inf, yend=Inf) +
  theme_bw() +
  theme(title =element_text(size=12),
        axis.title.x = element_text(colour = "black", size = 12),
        axis.title.y = element_text(colour = "black", size = 12),
        axis.text.x = element_text(colour = "black", size = 10, vjust = 0.5, hjust = 0.5, angle = 0),
        axis.text.y = element_text(colour = "black", size = 10, hjust = 1),
        axis.line = element_line(colour = "black", linewidth = rel(1)),
        strip.text = element_text(size = 12, colour = "black"),
        strip.background=element_blank(),
        legend.position = c(0.01, 0.47),  
        legend.justification = c(0, 1),
        legend.background = element_rect(fill = "white", color = "white", linewidth = 0),
        legend.text = element_text(colour = "black", size = 9),
        legend.title = element_text(colour = "black", size = 10),
        legend.box = "horizontal",  
        legend.spacing.x = unit(-0.2, "cm"),
        legend.box.background = element_blank(),
        legend.axis.line = element_blank(),
        panel.border = element_blank(),
        panel.background = element_rect(fill='transparent'),
        plot.background = element_rect(fill='transparent', color=NA),
        plot.margin = unit(c(0.2,0.2,0.2,0.45), "cm"))
ggsave(filename = "output/supfig3_observed_probability_dementia_country.svg", plot=fig_combine, width=8, height = 6)

# Prevalence    -----------------------------------------------------------

bootdata_aggregated <- read_rds("intermediate/aggregtedData_dementia_boot_bothcountry.rds")

bootdata4prev <- bootdata_aggregated %>% 
  mutate(sex=factor(sex,
                    levels=c("men", "women"),
                    labels=c("Men", "Women")),
         country=factor(country,
                        levels=c("sweden", "japan"),
                        labels=c("Sweden", "Japan"))) %>% 
  group_by(bootid, country, sex, age, status_start) %>% 
  summarise(n=sum(Cases)) %>% 
  group_by(bootid, country, sex, age) %>% 
  mutate(total=sum(n),
         prop=n/total) %>% 
  ungroup() %>% 
  mutate(dementia=factor(status_start, levels=1:2, labels=c("No dementia", "Dementia")),
         prop=if_else(is.nan(prop), 0, prop)) %>% 
  filter(dementia=="Dementia")

fig_prev <- bootdata4prev %>% 
  filter(bootid==0) %>% 
  left_join(
    bootdata4prev %>% 
      filter(bootid!=0) %>% 
      summarise(conf.low=quantile(prop, probs=0.025), 
                conf.high=quantile(prop, probs=0.975), 
                .by=c(country, sex, age)),
    by=c("country", "sex", "age")) %>% 
  mutate(across(c(prop, conf.low, conf.high), ~.x*100)) %>% 
  ggplot(data=., aes(y=prop, x=age)) +
  geom_line(aes(color=country, fill=country), linewidth=0.5)+
  geom_ribbon(aes(ymax=conf.high, ymin=conf.low, fill=country), alpha=0.4)+
  theme(plot.margin = unit(c(0.2,0.4,0.2,0.2), "cm")) +
  facet_wrap(~sex, scales = "free")+
  labs(y="Prevalence of dementia, %", x="Age", color=NULL, fill=NULL) +
  scale_y_continuous(breaks=seq(0, 75, 5), limits = c(0, 75), expand = c(0,0)) +
  scale_x_continuous(breaks=seq(75, 105, 5), limits = c(75, 105), expand = c(0,0)) +
  scale_fill_manual(values = c("Sweden"="#FFCD00", "Japan"="#BC002D"))+
  scale_color_manual(values = c("Sweden"="#FFCD00", "Japan"="#BC002D"))+
  annotate("segment", x=-Inf, xend=-Inf, y=-Inf, yend=Inf)

ggsave(filename = "output/fig1_prevalence_dementia.pdf", plot=fig_prev, width=6, height = 4)

# Lifetime risk -----------------------------------------------------------

probs_all <- read_rds("intermediate/gam_smoothed_probability_boot.rds")

age_want=seq(75,100, 0.25)
# 75 + (start - 1) * 0.25=age_want
start=(age_want-75)*4+1

trans <- dtms(transient=c("N", "C"),
              absorbing="D",
              timestep=1/4,
              timescale=1:120) 

probs <- probs_all %>%
  mutate(age=age*4-299, # Multiply 4
         P=p,
         across(c(status_start, status_end), ~case_when(.x==1 ~ "N",
                                                        .x==2 ~ "C",
                                                        .x==3 ~ "D") %>% 
                  factor(levels=c("N", "C", "D"))),
         from=paste0(status_start, "_", age),
         to=if_else(status_end=="D", status_end, paste0(status_end, "_", age+1))) %>% 
  select(bootid, country, sex, from, time=age, to, P) %>% 
  group_by(bootid, country, sex) %>% 
  nest()

probs$data <- map(probs$data, function(.x) {
  class(.x) <- c("dtms_probs", "data.frame")
  return(.x)  # Important: return the modified object
})

probs <- probs %>% 
  mutate(t=map(.x=data, .f=~dtms_matrix(dtms=trans,
                                        probs=.x)))

lifetimerisk_table_boot <- probs %>% 
  mutate(C=map(.x=t, .f=~dtms_risk(dtms=trans,
                                   matrix=.x,
                                   start_time=start, # 75 + (start_time - 1) * 0.25
                                   end_time=120,
                                   start_state="N",
                                   risk="C")),
         C=map(.x=C, .f=~as_tibble(.x) %>% 
                 mutate(from=names(.x)))) %>% 
  pivot_longer(cols=C,
               names_to="to",
               values_to="prop") %>% 
  unnest(prop) %>% 
  mutate(baseage=str_sub(from, 3, 10) %>% as.numeric(),
         age=(baseage-1)*0.25+75,
         from=str_sub(from, 1, 1)) %>% 
  select(-c(data, t)) %>% 
  rename(prob=value) %>% 
  ungroup()

lifetimerisk_table_boot %>% 
  filter(bootid==0) %>% 
  select(country, age, sex, prob) %>% 
  left_join(
    lifetimerisk_table_boot %>% 
      filter(bootid!=0) %>% 
      summarise(conf.low=quantile(prob, probs=0.025), 
                conf.high=quantile(prob, probs=0.975), 
                .by=c(country, age, sex)), 
    by=c("country", "age", "sex")) |> 
  stylable()
