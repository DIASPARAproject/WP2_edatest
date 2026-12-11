

library(mgcv)
library(dplyr)
library(gratia)
library(ggplot2)
years=1990:2018

load("eda_simulate.rdata")
# myfiles <- list.files(path = "output/", full.names = TRUE) 
# results = bind_rows(lapply(myfiles, function(f) read.table(f, sep = ";", header=TRUE)))

results <- bind_rows(results)

nety0 <- network %>%
  mutate(year = min(years),
         ef_wetted_area = 600)|>
#  select(!all_of(c("x","y"))) |>
  filter(idsegment != "FR30030") #this segment is far away and as incorrect attributes

true_state_ref <- nety0 %>%
  group_by(emu) %>%
  filter(idsegment == min(idsegment, na.rm=TRUE)) %>%
  ungroup() %>%
  mutate(reflogit = predict(model_delta2, newdata=., type="link"),
         reflog = predict(model_gamma2, newdata=., type="link"))


nety0$gammalog=predict(model_gamma2, newdata=nety0,type="link")
nety0$deltalogit=predict(model_delta2,newdata=nety0,type="link")
nety0$gamma=model_gamma2$family$linkinv(nety0$gammalog)
nety0$delta=model_delta2$family$linkinv(nety0$deltalogit)


biomass_true_state = do.call(bind_rows,lapply(years, function(y){
  if (y == min(years)){
    nety <- nety0
  } else{
    ref2 <- true_state_ref %>%
      mutate(year=y) %>%
      mutate(ylogit = predict(model_delta2, newdata=., type="link"),
             ylog = predict(model_gamma2, newdata=., type="link")) %>%
      mutate(offsetlogit=ylogit-reflogit,
             offsetlog=ylog-reflog) %>%
      select(emu,offsetlog,offsetlogit)
    nety <- nety0 %>%
      mutate(year=y) %>%
      left_join(ref2, by = "emu") %>%
      mutate(gamma = model_gamma2$family$linkinv(gammalog+offsetlog),
             delta = model_delta2$family$linkinv(deltalogit+offsetlogit))
  }
  nety %>%
    group_by(emu,year ) %>%
    summarize(B=sum(delta*gamma*lengthriverm * riverwidthm,na.rm = TRUE), .groups =  "keep") %>%
    ungroup()
}))



res_and_true <- bind_rows(results) |>
  left_join(biomass_true_state, by = c("emu", "year")) |>
  mutate(inq95 = (B <= q97.5) & (B >= q2.5),
         inq90 = (B <= q95) & (B >= q5),
         inq80 = (B <= q90) & (B >= q10),
         inq50 = (B <= q75) & (B >= q50)) |>
  group_by(iter, emu, f, nb) |>
  summarize(cor = cor(B, q50),
            across(starts_with("inq"), ~sum(.x) ),
            .groups = "keep") |>
  ungroup()


res_and_true <- res_and_true |>
  mutate(f = ifelse(f == "create_sampling_length",
                    "stratified",
                    "random"))

res_and_true |> ggplot(aes(x = cor, col = f)) +
  geom_histogram() +
  facet_grid(nb ~ emu) 

g <- res_and_true |> ggplot(aes(x = as.factor(nb), y = cor, col = f)) + geom_boxplot() +
  facet_wrap(~emu)+ 
  theme_bw() + 
  scale_color_brewer("design", type = "qual", palette = "Set1") +
  xlab("sample size") + ylab(expression(C[{region *"," *j}]))
ggsave("correlation.svg", g, height = 14/2.54, width = 16/2.54, dpi = 300, units = "in")

g <- res_and_true |> ggplot(aes(x = as.factor(nb), y = inq80, col = f)) + geom_boxplot() +
  facet_wrap(~emu) + 
  theme_bw() + 
  scale_color_brewer("design", type = "qual", palette = "Set1") +
  xlab("sample size") + ylab(expression(G[{region *"," *j}])) +
  geom_hline(yintercept = 2018-1989, lty = 2)

ggsave("precision.svg", g, height = 14/2.54, width = 16/2.54, dpi = 300, units = "in")


res_and_true |> filter(emu !="FR_Rhon") |>
  ggplot(aes(x = cor, y = inq80, col = f)) + geom_point(aes(col=as.factor(nb),
                                                            shape = f)) 

res_and_true = res_and_true |>
  mutate(nb_fac = factor(nb, levels = c(100,80,60,40,20)))


# 
# 
# 
# 
# library(nlme)
# m1 <- lme(cor ~ nb_fac,random=~1|emu,data=res_and_true)
# anova(m1)
# 
# 
# 
# library(multcomp)
# tuk <- glht(m1, linfct = mcp(nb_fac = "Tukey"))
# summary(tuk)
# 

kruskal.test(cor ~ nb_fac, data = res_and_true |> dplyr::filter(emu == "FR_Loir")) #(puis dunn_test du package rstatix pour le post-hoc).

cor_dunn <- res_and_true %>%
  group_by(emu, f) %>%
  rstatix::dunn_test(cor ~ nb_fac) |>
  filter(group1 == 100) |>
  dplyr::select(all_of(c("emu", "f","group2", "p.adj.signif"))) |>
  tidyr::pivot_wider(id_cols = c("emu","f"), names_from = "group2", values_from = "p.adj.signif") |>
  rename(c("EMU" = "emu", "design" = "f")) |>
  flextable::flextable()

save(cor_dunn, file = "cor_dun.rdata")


good_dunn <- res_and_true %>%
  group_by(emu, f) %>%
  rstatix::dunn_test(inq80 ~ nb_fac) |>
  filter(group1 == 100) |>
  dplyr::select(all_of(c("emu", "f","group2", "p.adj.signif"))) |>
  tidyr::pivot_wider(id_cols =  c("emu","f"), names_from = "group2", values_from = "p.adj.signif")|>
  rename(c("EMU" = "emu", "design" = "f")) |>
  flextable::flextable()

save(good_dunn, file = "good_dunn.rdata")

res_and_true %>%
  group_by(emu, nb) %>%
  rstatix::dunn_test(inq80 ~ f) |>
  dplyr::select(all_of(c("emu", "nb","group2", "p.adj.signif"))) |>
  tidyr::pivot_wider(id_cols =  c("emu","nb"), names_from = "group2", values_from = "p.adj.signif")


res_and_true %>%
  group_by(emu, nb) %>%
  rstatix::dunn_test(cor ~ f) |>
  dplyr::select(all_of(c("emu", "nb","group2", "p.adj.signif"))) |>
  tidyr::pivot_wider(id_cols =  c("emu","nb"), names_from = "group2", values_from = "p.adj.signif")




  ggplot(biomass_true_state,
         aes(x = year,
             y = B)) + 
    geom_line() +
  geom_ribbon(data = results |>
                mutate(f = ifelse(f == "create_sampling_length",
                                  "stratified",
                                  "random")) |>
                #filter(emu %in% c("FR_Loir", "FR_Garo")) |>
                group_by(emu, nb, year, f) %>%
                summarize(Qinf = quantile(q50, 0.025),
                          Qsup = quantile(q50, 0.975),
                          .groups = "keep") %>%
                ungroup(),
              aes(x = year,
                  ymin = Qinf,
                  ymax = Qsup,
                  fill = f),
              alpha = .21,
              inherit.aes = FALSE) +
  facet_grid(emu~nb, scales = "free_y") +
  scale_y_log10() +
  theme_bw() +
  xlab("") + 
  ylab("Abundance") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
  scale_fill_brewer("design", type = "qual", palette = "Set1") 

ggsave("trends.svg", width = 16/2.54, height = 16/2.54, dpi = 300)

save(correlations, file = "eda_simulate2.rdata")




results %>% left_join(biomass_true_state, by = c("emu","year"), suffix(".iter",".true"))  |>
  filter(emu == "FR_Loir") 
  
