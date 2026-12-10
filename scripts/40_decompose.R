# Variance decomposition from the fitted main model (model.rds); no new fit. Hyperparameter variance from 4000 draws (seed 30) plus the ratio of empirical variances of the posterior-mean random effects.
# Usage (from the repository root): Rscript scripts/40_decompose.R runs/K_main/results/M00_main/model.rds
f<-readRDS(commandArgs(TRUE)[1]);set.seed(30);mh<-f$marginals.hyperpar;nm<-names(mh);dir.create("results",showWarnings=FALSE)
out<-list();for(k in grep("^Precision",nm,value=TRUE)){x<-1/INLA::inla.rmarginal(4000,mh[[k]]);out[[k]]<-quantile(x,c(.025,.5,.975))}
print(do.call(rbind,out))
print(f$summary.hyperpar[,c(1,3,5)])
r<-f$summary.random;cat("random:",names(r),"\n")
n<-229;a<-r$area$mean[1:n];t<-r$time$mean;y<-r$yiid$mean;i<-r$id$mean
v<-c(area=var(a),time_rw1=var(t),year_iid=var(y),area_year=var(i));print(round(v,5));print(round(v/sum(v),3))
write.csv(data.frame(component=names(v),var=v,share=v/sum(v)),"results/decomposition_empirical_variance.csv",row.names=FALSE)
saveRDS(list(area=a,time=t,yiid=y,id=i),"results/random_effect_means.rds")
# As specified: median and 95% interval of the 1/tau hyperparameter draws, and the area-by-year / area ratio (per draw)
set.seed(30);sa<-function(k)1/INLA::inla.rmarginal(4000,mh[[k]]) # seed set once so the four marginals are drawn independently
va<-sa("Precision for area");vi<-sa("Precision for id");vt<-sa("Precision for time");vy<-sa("Precision for yiid")
q<-function(x)quantile(x,c(.5,.025,.975))
H<-rbind(area_bym2=q(va),area_year=q(vi),time_rw1=q(vt),year_iid=q(vy),ratio_areayear_to_area=q(vi/va))
print(round(H,5));write.csv(data.frame(component=rownames(H),H,check.names=FALSE),"results/decomposition_hyperparameters.csv",row.names=FALSE)
