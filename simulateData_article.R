
load("rn_rna.Rdata") #rn_rna, rn_rnag

load("calibration_dataset_delta_gamma_2020.Rdata")
library(mgcv)
library(dplyr)
library(gratia)
library(mvnfast)

library(pbapply)

years=1990:2018

network <- rn_rna %>%
  filter(startsWith(as.character(emu),"FR") & startsWith(as.character(idsegment),"FR") &
           !as.character(emu) %in% c("FR_Rhin", "FR_Meus") &
           !is.na(riverwidthm) & !is.na(cs_height_10_n) & !is.na(cs_height_10_p) &
           !is.na(distanceseakm.) & !is.na(altitudem.) & !is.na(lengthriverm) &
           !is.na(lddws) & !is.na(hydraulicdensityperm2.) & !is.na(dist_from_gibraltar_km)) %>%
  select(-all_of(c("gamma","delta","density")))
rm("rn_rna")


allsegments <- read.table("segment_centroids.csv", header = TRUE, sep = ";")

network <- network |> 
  left_join(allsegments, by = "idsegment") |>
  filter(!(x>8.19&y<44)) # remove corsica

set.seed(1)


library(ggplot2)
library(dplyr)
ddd |>
  group_by(emu, year) |>
  summarise(n = n()) |>
  mutate(cat = cut(n, breaks = c(0, 10, 20, 50, 100, 200, 500, 1000))) |>
  ggplot(aes(x = year, y = emu, fill = cat)) +
  geom_tile() + 
  theme_bw() +
  xlab("") + ylab("EMU") +
  scale_fill_viridis_d("number of operations") +
  xlim(1990, 2018)

ggsave("nb_elecrofishing.png", dpi = 300, width = 16 / 2.54, height = 16/2.54)

ddd <- ddd %>%
  filter(startsWith(as.character(emu), "FR") & year >=1990 &
           !as.character(emu) %in% c("FR_Rhin", "FR_Meus"))




ddg  <- ddg %>%
  filter(startsWith(as.character(emu), "FR") & year >=1990 &
           !as.character(emu) %in% c("FR_Rhin", "FR_Meus"))
# model_delta2 <- mgcv::gam(densCS>0 ~ s(year, by=as.factor(emu), k = 10)  + 
#                             emu +
#                             s(ef_wetted_area, k=5) +
#                             s(altitudem., k=5) +		
#                             s(dist_from_gibraltar_km, k=15) +
#                             s(hydraulicdensityperm2., k=6) +
#                             s(lddws, k=6)+
#                             ef_fishingmethod+
#                             s(cs_height_10_p., bs='tp', k=6)+
#                             s(distanceseakm.,bs='tp', k=6),
#                           family = binomial,
#                           data=ddd,
#                           ctrl=list(nthreads=8),
#                           method="REML")

library(tidyr)

# load("dddd_2021.Rdata")
# library(tidyr)
# dddd <- (dddd %>%
#            arrange(AIC)%>%
#            dplyr::select(1,2,3,5,6)%>%
#            unnest('cols'=c(gla))%>%
#            dplyr::select(gammodel)%>%
#            slice(1)%>%
#            pull())[[1]] 
# rm(dddd)

model_delta2 <- mgcv::gam(densCS>0 ~ s(year, by = emu, k = 10) +
                            emu + s(ef_wetted_area, k = 5) +
                            s(altitudem., k = 5) +
                            s(dist_from_gibraltar_km, k = 15) +
                            s(hydraulicdensityperm2., k = 6) + 
                            s(lddws, k = 6) + 
                            ef_fishingmethod + 
                            s(cs_height_10_p., bs = "tp", k = 6) +
                            s(distanceseakm., bs = "tp", k = 6),
                          family = binomial,
                          data=ddd,
                          ctrl=list(nthreads=8),samfrac=0.25,
                          method="REML")


# model_gamma2 <- mgcv::gam(densCS ~ s(year, by=emu, k = 6)  + 
#                             altitudem. * emu + 
#                             riverwidthm + emu + 
#                             te(cs_height_10_n., 
#                                distanceseakm., by = emu, k = c(5, 5)),	
#                           data=ddg,family = Gamma(link="log"),
#                           ctrl=list(nthreads=8),samfrac=0.25,
#                           method="REML")

# load("dddg_2021.Rdata")
# dddg <- (dddg %>%
#           arrange(AIC)%>%
#           dplyr::select(1,2,3,5,6)%>%
#           unnest('cols'=c(gla))%>%
#           dplyr::select(gammodel)%>%
#           slice(1)%>%
#           pull())[[1]] 
# 
# rm(dddg)
# 

model_gamma2 <- mgcv::gam(densCS ~ s(year, by = emu, k = 6) +
                            s(distanceseakm., bs = "tp", k = 4) +
                            s(altitudem., k = 4) +
                            ti(altitudem., distanceseakm., k = 4) +
                            ti(cs_height_10_p., distanceseakm., k = 4) + 
                            ef_fishingmethod + 
                            s(dist_from_gibraltar_km, k = 6) + 
                            s(hydraulicdensityperm2., k = 4) +
                            emu +
                            s(cs_height_10_p., k = 6),	
                          data=ddg,family = Gamma(link="log"),
                          ctrl=list(nthreads=8),samfrac=0.25,
                          method="REML")


getCI <- function(mod_bin, mod_gam, newdata, chol_bin, chol_gam, nsim = 1000){
  X_bin <- model.matrix(mod_bin, newdata)
  X_gam <- model.matrix(mod_gam, newdata)
  
  beta_bin_sim <- mvnfast::rmvn(nsim, mu = coef(mod_bin), sigma = chol_bin, ncores = 8, isChol = TRUE)
  beta_gam_sim <- mvnfast::rmvn(nsim, mu = coef(mod_gam), sigma =chol_gam, ncores = 8, isChol = TRUE)
  
  p_sim <- mod_bin$family$linkinv(X_bin %*% t(beta_bin_sim))
  mu_pos_sim <- mod_gam$family$linkinv(X_gam %*% t(beta_gam_sim))
  mu_sim <- p_sim * mu_pos_sim
  mu_sim
  #apply(mu_sim, 1, quantile, probs = c(.025, .975))
}





create_sampling_random <- function(nb){
  observe_ef_wetted <- ddd %>%
    select(idsegment, ef_wetted_area) %>%
    left_join(network %>%
                mutate(wetted = lengthm * riverwidthm) %>%
                select(idsegment, wetted), by = "idsegment") %>%
    mutate(prop_ef_wetted=ef_wetted_area / wetted) %>%
    select(prop_ef_wetted) %>%
    pull()
  network %>%
    group_by(emu) %>%
    slice_sample(n = nb) %>%
    ungroup()%>%
    mutate(prop_ef_wetted = sample(observe_ef_wetted, nrow(.))) %>%
    mutate(ef_wetted_area = prop_ef_wetted * lengthm * riverwidthm) %>%
    mutate(ef_wetted_area=pmax(pmin(ef_wetted_area, 3000, na.rm=TRUE),
                               1, na.rm=TRUE)) %>%
    mutate(ef_fishingmethod = "com")
  
}



create_sampling_length <- function(nb){
  observe_ef_wetted <- ddd %>%
    select(idsegment, ef_wetted_area) %>%
    left_join(network %>%
                mutate(wetted = lengthm * riverwidthm) %>%
                select(idsegment, wetted), by = "idsegment") %>%
    mutate(prop_ef_wetted=ef_wetted_area / wetted) %>%
    select(prop_ef_wetted) %>%
    pull()
  
  network %>%
    group_by(emu) %>%
    mutate(classlength = as.integer(cut(distanceseam, 
                                        breaks = quantile(distanceseam, probs = c(0, .2, .4, .6, .8, 1)),
                                        include.lowest = TRUE)
                                    
    ) 
    ) %>%
    ungroup() |>
    group_by(emu, classlength) |>
    slice_sample(n = nb/5) %>%
    ungroup() %>%
    mutate(prop_ef_wetted = sample(observe_ef_wetted, nrow(.))) %>%
    mutate(ef_wetted_area = prop_ef_wetted * lengthm * riverwidthm) %>%
    mutate(ef_wetted_area=pmax(pmin(ef_wetted_area, 3000, na.rm=TRUE),
                               1, na.rm=TRUE)) %>%
    mutate(ef_fishingmethod = "com")
}


simulate_data <- function(nb=20, sampling_function=create_sampling_length, years = 1990:2018, nsim = 1000){
  dataset <- bind_rows(lapply(years, function(y){
    stations <- sampling_function(nb)
    stations$year <- y
    
    deltadata <- runif(nrow(stations)) <= predict(model_delta2, newdata=stations,
                                                  type = "response") 
    
    sim_dist <- gratia:::get_family_rd(model_gamma2)
    scale <- model_gamma2[["scale"]]
    
    gammadata <- sim_dist(mu = predict(model_gamma2, newdata=stations, type = "response"),
                          scale = scale)
    
    simulated_data <- cbind.data.frame(stations,
                                       data.frame(densCS = gammadata * deltadata))
    
  }))
  dataset <- dataset %>%
    mutate(emu = factor(emu, levels=levels(model_delta2$model$emu)))
  
  # model_delta_bis <- mgcv::gam(densCS>0 ~ s(year, by=as.factor(emu), k = 10)  + 
  #                                emu +
  #                                s(ef_wetted_area, k=5) +
  #                                s(altitudem., k=5) +		
  #                                s(dist_from_gibraltar_km, k=15) +
  #                                s(hydraulicdensityperm2., k=6) +
  #                                s(lddws, k=6)+
  #                                s(cs_height_10_p., bs='tp', k=6)+
  #                                s(distanceseakm.,bs='tp', k=6),
  #                              family = binomial,
  #                              data=dataset,
  #                              ctrl=list(nthreads=1),
  #                              method="REML", start=coef(model_delta2)[!startsWith(names(coef(model_delta2)),"ef_fishing")])
  # 
  
  model_delta_bis <- mgcv::gam(densCS>0 ~ s(year, by = emu, k = 10) +
                                 emu + s(ef_wetted_area, k = 5) +
                                 s(altitudem., k = 5) +
                                 s(dist_from_gibraltar_km, k = 15) +
                                 s(hydraulicdensityperm2., k = 6) + 
                                 s(lddws, k = 6) + 
                                 #ef_fishingmethod + 
                                 s(cs_height_10_p., bs = "tp", k = 6) +
                                 s(distanceseakm., bs = "tp", k = 6),
                               family = binomial,
                               data=dataset,
                               ctrl=list(nthreads=1),
                               method="REML", start=coef(model_delta2)[!startsWith(names(coef(model_delta2)),"ef_fishing")])
  
  chol_bin <- chol(vcov(model_delta_bis))
  
  # model_gamma_bis <- mgcv::gam(densCS ~ s(year, by=as.factor(emu), k = 6)  + 
  #                                altitudem. * emu + 
  #                                riverwidthm + emu + 
  #                                te(cs_height_10_n., 
  #                                   distanceseakm., by = as.factor(emu), k = c(5, 5)),	
  #                              data=dataset %>% filter(densCS>0),family = Gamma(link="log"),
  #                              ctrl=list(nthreads=1),
  #                              method="REML", start=coef(model_gamma2))
  # 
  
  model_gamma_bis <- mgcv::gam(densCS ~ s(year, by = emu, k = 6) +
                                 s(distanceseakm., bs = "tp", k = 4) +
                                 s(altitudem., k = 4) +
                                 ti(altitudem., distanceseakm., k = 4) +
                                 ti(cs_height_10_p., distanceseakm., k = 4) + 
                                 #ef_fishingmethod + 
                                 s(dist_from_gibraltar_km, k = 6) + 
                                 s(hydraulicdensityperm2., k = 4) +
                                 emu +
                                 s(cs_height_10_p., k = 6),	
                               data=dataset %>% filter(densCS>0),family = Gamma(link="log"),
                               ctrl=list(nthreads=1),
                               method="REML", start=coef(model_gamma2)[!startsWith(names(coef(model_gamma2)),"ef_fishing")])
  chol_gam <- chol(vcov(model_gamma_bis))
  
  nety0 <- network %>%
    mutate(year = min(years),
           ef_wetted_area = 600) 
  
  res <- bind_rows(lapply(years, function(ye){
    print(ye)
    nety0 <- nety0 |> mutate(year = ye)
    pred <- getCI(model_delta_bis, model_gamma_bis, nety0, chol_bin, chol_gam, nsim)
    pred <- pred * nety0$lengthriverm * nety0$riverwidthm
    
    res <- as.data.frame(pred) |>
      mutate(emu = nety0$emu) |>
      group_by(emu)|>
      summarise(across(everything(), sum)) |>
      ungroup()
    res2 <- t(apply(as.matrix(res[, -1]),
                    1,
                    function(x) quantile(x, c(0.025,.05, .1,.25,.5, .75, .9, .95,0.975)))) |>
      as.data.frame() |>
      setNames(c("q2.5", "q5","q10","q25","q50","q75", "q90", "q95","q97.5")) |>
      mutate(emu = res$emu,
             year = ye)
    res2
  }))
  rm("dataset")
  res
}
library(parallel)
comb=expand.grid(nb=c(20,40,60,80,100),
                 f=c("create_sampling_length", "create_sampling_random"),
                 iter=1:100)

debut=Sys.time()

results = parallel::mclapply(seq_len(nrow(comb)), function(r) {
  nb <- comb$nb[r]
  fs <- comb$f[r]
  i <- comb$iter[r]
  print(paste("comb", nb, fs))
  
  print(paste("comb", nb, fs,i))
  tryCatch({
    res <- simulate_data(nb, get(as.character(fs)), 1990:2018)
    res <- res %>%
      mutate(nb = nb, 
             iter = i,
             f = fs)},
    error=function(e){
    },
    finally = {res})
  write.table(res,paste("output/eda_res",
                        nb,
                        fs,
                        i,
                        ".csv",
                        sep ="_"),
              sep = ";", 
              row.names = FALSE,
              col.names = TRUE)
  
  return(res)

}, mc.cores = parallel::detectCores() - 1)
end=Sys.time()


save.image("eda_simulate.rdata")




##### graph to illsutrate


load("eda_simulate.rdata")


library(sf)
library(rnaturalearth)
library(rnaturalearthdata)
allsegments <- read.table("segment_centroids.csv", header = TRUE, sep = ";")

get_maps <- function(stations){
  deltadata <- runif(nrow(stations)) <= predict(model_delta2, newdata=stations,
                                                type = "response") 
  
  sim_dist <- gratia:::get_family_rd(model_gamma2)
  scale <- model_gamma2[["scale"]]
  
  gammadata <- sim_dist(mu = predict(model_gamma2, newdata=stations, type = "response"),
                        scale = scale)
  
  simulated_data <- cbind.data.frame(stations,
                                     data.frame(densCS = gammadata * deltadata))
  
  
  
  segments <- simulated_data$idsegment
  seg <- allsegments |>
    dplyr::filter(idsegment %in% segments)
  
  france <- ne_countries(country = "France", scale = 10)
  ggplot(france) + geom_sf() + geom_point(data = simulated_data |>
                                            left_join(seg, by = "idsegment"),
                                          aes(x = x,
                                              y = y,
                                              col = densCS)) +
    scale_colour_viridis_c("simulated density") +
    coord_sf(xlim = c(-8, 10),
             ylim = c(40, 52)) +
    xlab("") +
    ylab("") +
    theme_bw()
  
  
}
stations20 <- create_sampling_random(20)
y = 1998
stations60 <- create_sampling_length(60)


library(patchwork)
get_maps(stations20)/ get_maps(stations60)
ggsave("simulated_maps.png", width = 16/2.54, height = 16/2.54, dpi = 300)


