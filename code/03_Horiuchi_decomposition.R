source("code/00_function.R")

# Horiuchi Decomposition --------------------------------------------------

bootdata_aggregated <- read_rds("intermediate/gam_smoothed_probability_boot.rds") |> 
  left_join(read_rds("intermediate/gam_smoothed_probability_boot.rds") |> 
              filter(country=="sweden") %>% 
              select(bootid, age, status_start, status_end, sex, p_ref=p),
            by=c("bootid", "age", "status_start", "status_end", "sex"))

# Create ave_p
ave_p <- bootdata_aggregated %>% 
  pivot_wider(id_cols=c(bootid, age, sex, status_start, status_end),
              names_from=country,
              values_from=c(p)) |>
  mutate(p_ave=(japan+sweden)/2) %>% 
  select(-japan, -sweden)

trans <- dtms(transient=c("N", "C"),
              absorbing="D",
              timestep=1/4,
              timescale=1:120) 

probs <- bootdata_aggregated %>%
  left_join(ave_p, by=c("bootid", "age", "sex", "status_start", "status_end")) %>% 
  mutate(age=age*4-(299), # Multiply 4
         across(c(status_start, status_end), ~case_when(.x==1 ~ "N",
                                                        .x==2 ~ "C", # cognitive decline
                                                        .x==3 ~ "D") %>% 
                  factor(levels=c("N", "C", "D"))),
         from=paste0(status_start, "_", age),
         to=if_else(status_end=="D", status_end, paste0(status_end, "_", age+1))) %>% # used 1, not 0.25
  select(bootid, country, sex, from, time=age, to, P=p, P_ave=p_ave) %>% 
  group_by(bootid, country, sex) %>% 
  nest() %>% 
  ungroup()

rm(ave_p)

S <- bootdata_aggregated %>% 
  filter(age==75) %>% 
  distinct(bootid, country, sex, status_start, .keep_all=TRUE) %>% 
  mutate(total=sum(Tpop), .by=c(bootid, country, sex)) %>% 
  mutate(status_start=case_when(status_start==1 ~ "N",
                                status_start==2 ~ "C"),
         age=age*4-(299),
         prob=Tpop/total) %>% 
  pivot_wider(id_cols=c(bootid, sex),
              names_from=c(status_start, country),
              values_from=prob) %>% 
  mutate(N_1=(N_japan + N_sweden)/2,
         C_1=(C_japan + C_sweden)/2) %>% 
  # rename_with(~paste0(.x, "_1"), c("N", "C")) %>% 
  select(-c(N_japan, C_japan, N_sweden, C_sweden)) %>%
  group_by(bootid, sex) %>% 
  nest() %>% 
  mutate(data=map(.x=data, .f=~as.numeric(.x)))

rm(bootdata_aggregated)

S$data <- map(S$data, 
              function(.x){names(.x) <- c("N_1", "C_1")
              return(.x)})

decomp_component <- probs$data[[1]] %>% 
  filter(str_sub(from, 1, 1)!=str_sub(to, 1, 1)) %>% 
  select(decomp_from=from, decomp_to=to)

gc()
n_cores <- detectCores() - 1  # Leave one core free
cl <- makeCluster(n_cores)
registerDoParallel(cl)

decomp_parallel_func <- function(data){
  probs_decomp <- decomp_component %>% 
    slice(j) %>% 
    cross_join(probs  %>% 
                 filter(bootid==i)) %>% 
    unnest(data) %>% 
    mutate(P=if_else(decomp_from==from & decomp_to==to, P, P_ave)) %>% 
    {.->>temp} %>% 
    left_join(temp %>% 
                filter(decomp_from==from) %>% 
                filter(decomp_to==to|to=="D") %>% 
                group_by(country, sex, from, time) %>% 
                summarise(P_remain=1-sum(P)) %>% 
                mutate(to=paste0(str_sub(from, 1, 2), time+1)),
              by=c("country", "sex", "from", "time", "to")) %>% 
    mutate(P=if_else(is.na(P_remain), P, P_remain)) %>% 
    select(-P_ave, -P_remain) %>% 
    arrange(bootid, country, sex) %>% 
    group_by(decomp_from, decomp_to, bootid, country, sex) %>% 
    nest() %>% 
    ungroup()
  
  probs_decomp$data <- map(probs_decomp$data, function(.x) {
    class(.x) <- c("dtms_probs", "data.frame")
    return(.x) 
  })
  
  probs_decomp2 <- probs_decomp %>% 
    mutate(t = map(.x=data, .f=~dtms_matrix(dtms = trans, probs =.x)))
  
  probs_decomp2$t <- map(probs_decomp2$t, function(.x) {
    .x[is.nan(.x)] = 0
    return(.x) 
  })
  
  temp_combinedata <- probs_decomp2 %>% 
    select(-data) %>% 
    left_join(S %>% filter(bootid==i), by=c("bootid", "sex")) %>% 
    mutate(expectancy=map2(.x=t, .y=data, 
                           .f=~dtms_expectancy(dtms=trans,
                                               matrix=.x,
                                               start_distr=.y) %>% 
                             as_tibble() %>% 
                             mutate(base=c("N", "C", "Total")))) %>%  
    unnest(expectancy) %>% 
    select(-c(t, data))
  return(temp_combinedata)
}


clusterExport(cl, c("probs", 
                    "trans", 
                    "S", 
                    "decomp_parallel_func", 
                    "dtms_proper",
                    "dtms_combine",
                    "dtms_absorbing",
                    "dtms_gettime",
                    "dtms_in",
                    "dtms_expectancy"))

clusterEvalQ(cl, {
  library(tidyverse)
  library(dtms)
})


decomp_results <- foreach(i = 0:1000, .combine = "rbind", .multicombine = TRUE) %:%
  foreach(j = 1:360, .combine = "rbind", .multicombine = TRUE) %dopar% {
    decomp_parallel_func(probs)
  } %>%
  write_rds("intermediate/decomp_boottable.rds")

stopCluster(cl)

decomp_all <- read_rds("intermediate/decomp_boottable.rds") %>% 
  pivot_wider(id_cols = c(decomp_from, decomp_to, bootid, sex, base),
              names_from = country,
              values_from = c(N, C, TOTAL)) %>% 
  mutate(N_dif=N_japan-N_sweden,
         C_dif=C_japan-C_sweden,
         TOTAL_dif=TOTAL_japan-TOTAL_sweden,
         age=str_sub(decomp_from, 3, 5) %>% as.numeric()*0.25 +74.75,
         decomp_component=case_when(str_detect(decomp_to, "C") ~ "dementia incidence",
                                    str_detect(decomp_from, "N") & 
                                      decomp_to=="D" ~ "no dementia mortality",
                                    str_detect(decomp_from, "C") & 
                                      decomp_to=="D" ~ "dementia mortality"),
         age_int=floor(age)) %>% 
  summarise(TOTAL_dif=sum(TOTAL_dif), N_dif=sum(N_dif), C_dif=sum(C_dif), .by=c(bootid, sex, base, age_int, decomp_component))

read_rds("intermediate/le_dementia_statetime_boottable.rds") %>% 
  filter(basestate=="Total" & statetime=="Total") %>% 
  pivot_wider(id_cols=c(bootid, sex),
              names_from=country,
              values_from=value) %>% 
  mutate(total_dif=japan-sweden) %>% 
  left_join(decomp_all %>% 
              filter(base=="Total") %>% 
              select(bootid, sex, age=age_int, decomp_component, total_dif_decomp=TOTAL_dif) %>% 
              summarise(total_dif_decomp=sum(total_dif_decomp),
                        .by=c(bootid, sex)), by=c("bootid", "sex")) %>%
  mutate(residual=total_dif-total_dif_decomp) %>% 
  {.->>restore} %>% 
  filter(bootid==0) %>% 
  left_join(restore %>% 
              filter(bootid!=0) %>% 
              summarise(conf.low=quantile(residual, probs=0.025),
                        conf.high=quantile(residual, probs=0.975),
                        .by=sex)) %>% 
  select(sex, total_dif, total_dif_decomp, residual, conf.low, conf.high) %>% 
  {.->>residual4fig} %>%
  stylable()
rm(restore)

decomp_all %>% 
  filter(base=="Total") %>% 
  select(bootid, sex, base, age=age_int, decomp_component, total_dif=TOTAL_dif) %>% 
  summarise(total_dif=sum(total_dif),
            .by=c(bootid, sex, base, decomp_component)) %>% 
  {.->>restore} %>% 
  filter(bootid==0) %>% 
  left_join(restore %>% 
              filter(bootid!=0) %>% 
              summarise(conf.low=quantile(total_dif, probs=0.025),
                        conf.high=quantile(total_dif, probs=0.975),
                        .by=c(sex, base, decomp_component)),
            by=c("sex", "base", "decomp_component")) %>% 
  bind_rows(residual4fig %>% 
              select(sex, total_dif=residual, conf.low, conf.high) %>% 
              mutate(decomp_component="residual")) %>% 
  select(-c(bootid, base)) %>% 
  mutate(sex=factor(sex, levels=c("men", "women"), labels=c("Men", "Women")),
         decomp_component=factor(decomp_component, levels=c("dementia incidence", "no dementia mortality", "dementia mortality", "residual"))) %>% 
  arrange(sex) %>% 
  stylable()

fig <- decomp_all %>% 
  filter(base=="Total") %>%
  select(bootid, sex, base, age=age_int, decomp_component, total_dif=TOTAL_dif) %>% 
  summarise(total_dif=sum(total_dif),
            .by=c(bootid, sex, base, decomp_component)) %>% 
  {.->>restore} %>% 
  filter(bootid==0) %>% 
  left_join(restore %>% 
              filter(bootid!=0) %>% 
              summarise(conf.low=quantile(total_dif, probs=0.025),
                        conf.high=quantile(total_dif, probs=0.975),
                        .by=c(sex, base, decomp_component)),
            by=c("sex", "base", "decomp_component")) %>% 
  bind_rows(residual4fig %>% 
              select(sex, total_dif=residual, conf.low, conf.high) %>% 
              mutate(decomp_component="residual")) %>% 
  bind_rows(read_rds("intermediate/le_dementia_statetime_boottable.rds") %>% 
              filter(basestate=="Total" & statetime=="Total") %>% 
              pivot_wider(id_cols=c(bootid, sex),
                          names_from=country,
                          values_from=value) %>% 
              mutate(total_dif=japan-sweden) %>% 
              {.->>restore} %>% 
              filter(bootid==0) %>% 
              left_join(restore %>% 
                          filter(bootid!=0) %>% 
                          summarise(conf.low=quantile(total_dif, probs=0.025),
                                    conf.high=quantile(total_dif, probs=0.975),
                                    .by=sex)) %>% 
              select(sex, total_dif, conf.low, conf.high) |> 
              mutate(decomp_component="total")) |> 
  select(-c(bootid, base)) %>% 
  mutate(sex=factor(sex, levels=c("men", "women"), labels=c("Men", "Women")),
         decomp_component=factor(decomp_component, levels=c("total", "dementia incidence", "no dementia mortality", "dementia mortality", "residual"))) %>% 
  arrange(sex, decomp_component) |> 
  mutate(x=c(1.2, 2, 2.5, 3, 3.5,  5.7, 6.5,7,7.5,8)) %>% 
  ggplot(data=.)+
  geom_hline(yintercept = 0, linewidth=0.5, linetype="dashed", color="black")+
  geom_bar(aes(y=total_dif, x=x, fill=decomp_component), stat = "identity", width=0.4) +
  geom_errorbar(aes(ymax=conf.low, ymin=conf.high, x=x, group=decomp_component), position=position_dodge(0.6), width=0.1) +
  scale_x_continuous(
    breaks = c(Men = 2.2, Women = 6.7),
    labels = c("Men", "Women")
  ) +
  scale_y_continuous(breaks=seq(-1, 2, 0.5), 
                     minor_breaks = seq(-1, 2, 0.1),
                     limits = c(-1,2), expand = c(0,0)) +
  scale_fill_manual(values = c("total"="#525252", "dementia incidence"="#F4B400", "no dementia mortality"="#4285F4", "dementia mortality"="#DB4437", "residual"="grey"), #"Total"="grey",
                    breaks=c("total", "dementia incidence", "no dementia mortality", "dementia mortality", "residual"),
                    labels = c("Life expectancy", "Dementia risk", "Mortality risk without dementia", "Mortality risk with dementia", "Residual")) + #"Total", 
  labs(y="Difference, years\n (Japan - Sweden)", x=NULL, fill=NULL)+
  theme(axis.title = element_text(colour = "black", size = 12),
        axis.text = element_text(colour = "black", size = 10, vjust = 0.5, hjust = 0.5, angle = 0),
        axis.ticks.x = element_blank(),
        axis.line.x =  element_blank(),
        panel.grid.major.x = element_blank(),
        legend.text = element_text(colour = "black", size = 11))+
  guides(fill=guide_legend(nrow=3,byrow=TRUE))

ggsave(filename = "output/fig3_decomposition.pdf", plot=fig, width=6, height = 5)
# ggsave(filename = "output/fig3_decomposition.svg", plot=fig, width=6, height = 5)


fig <- decomp_all %>% 
  filter(base=="Total") %>% 
  select(bootid, sex, base, age=age_int, decomp_component, total_dif=TOTAL_dif) %>% 
  {.->>restore} %>% 
  filter(bootid==0) %>% 
  left_join(restore %>% 
              filter(bootid!=0) %>% 
              summarise(conf.low=quantile(total_dif, probs=0.025),
                        conf.high=quantile(total_dif, probs=0.975),
                        .by=c(sex, base, age, decomp_component)),
            by=c("sex", "base", "age", "decomp_component")) %>% 
  select(-bootid) %>% 
  mutate(sex=factor(sex, levels=c("men", "women"), labels=c("Men", "Women")),
         decomp_component=factor(decomp_component, levels=c("dementia incidence", "no dementia mortality", "dementia mortality"))) %>%   # filter(dementia=="Healthy") %>% 
  ggplot(data=.)+
  geom_hline(yintercept = 0, linewidth=0.5, linetype="dashed", color="black")+
  geom_ribbon(aes(ymax=conf.high, ymin=conf.low, x=age, fill=decomp_component), linewidth=0.1, alpha=0.5)+
  geom_line(aes(y=total_dif, x=age, color=decomp_component, group=decomp_component), linewidth=0.5)+
  scale_y_continuous(breaks=c(0, seq(-0.08, 0.1, 0.02)), limits = c(-0.08, 0.1), minor_breaks = seq(-0.08, 0.1, 0.01), expand = c(0,0))+
  scale_x_continuous(breaks=seq(75, 105, 5), expand = c(0,0))+
  labs(y="Difference, year\n (Japan − Sweden)", x="Age", color=NULL, fill=NULL) +
  scale_color_manual(values = c("dementia incidence"="#F4B400", "no dementia mortality"="#4285F4", "dementia mortality"="#DB4437"), #"Total"="grey",
                     breaks=c("dementia incidence", "no dementia mortality", "dementia mortality"),
                     labels = c("Dementia risk", "Mortality risk without dementia", "Mortality risk with dementia")) + 
  scale_fill_manual(values = c("dementia incidence"="#F4B400", "no dementia mortality"="#4285F4", "dementia mortality"="#DB4437"), #"Total"="grey",
                    breaks=c("dementia incidence", "no dementia mortality", "dementia mortality"),
                    labels = c("Dementia risk", "Mortality risk without dementia", "Mortality risk with dementia")) + 
  theme(axis.line.x=element_blank(),
        axis.ticks.x=element_blank())+
  facet_grid2(.~sex, scales = "free_y", independent = "y")

# ggsave(filename = "output/supfig5_agedecomposition.pdf", plot=fig, width=8, height =4)
ggsave(filename = "output/supfig7_agedecomposition.svg", plot=fig, width=8, height =4)
