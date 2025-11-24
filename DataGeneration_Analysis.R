#################### LOAD LIBRARIES #######################################

library(spatstat)
library(MASS)
library(ggplot2)
library(plotly)
library(zeallot)
library(fourPNO)
library(fMultivar)
library(akima)
library(sn)
library(Matrix)
library(profvis)
library(kernlab)
library(mvtnorm)
library(xtable)
library(pracma)
library(patchwork)
library(viridis)
library(scico)
library(RColorBrewer)
library(pals)
library(tictoc)
library(waveslim)
library(wavethresh)
library(aws)

#################### GENERATION OF OBSERVATIONS ##############
n <- 1000
X_i <- runif(n, 0,1)

# classification threshold
# hard threshold
f <- function(x){
  ifelse(x < 2/5, 4/5, 1/10) + ifelse(x > 7/10, 4/10, 1/10)
} 
# sigmoid 
f <- function(x){
  1/(1 + exp(-(9*x-5)))
} 
# Block function Savva 116
{
  K_j <- function(t){
    (1 + sign(t))/2
  }
  t_j = c(0.1,0.25,0.40,0.71) #c(0.1,0.13,0.15,0.23,0.25,0.40,0.44,0.65,0.76,0.78,0.81)
  h_j = c(0.3,-0.4,0.5,-0.3) # c(4,-5,3,-4,5,-4.2,2.1,4.3,-3.1,2.1,-4.2)
  f <- function(x){
    (0.11 + h_j %*% K_j(mapply(function(x){x - t_j}, x)))[1,]
  }
}
# HeaviSine
{
  f <- function(x){
    1/4*(3 + sin(4*pi*x) - sign(x - 0.3) - sign(0.72 - x))
  }
}

# observations
Y_i <- rbinom(n, 1, prob = f(X_i))

#

plot(seq(0, 1, length.out = 512), 
     f(seq(0, 1, length.out = 512)), 
     type ="l", main = "True classification function f", ylab = "intensity", xlab = "covariate values")

apply(cbind(X_i, Y_i), 1, function(x){rug(x[1], side = 1+2*x[2])})

#################### WAVELET BASIS CONTRUCTION ########################

# 1. Generate a non-stationary auxiliary signal
set.seed(123)
length = 2^8
t <- seq(0, 1, length.out = length)
signal <- log(f(t)/(1-f(t)))

# 2. Perform DWT with Daubechies wavelet (e.g. d8)
K <- log2(length)
refl = TRUE
wt <- dwt(signal, wf="haar", n.levels=K, boundary = ifelse(refl, "reflection", "periodic"))

# 3. Full set of Daubechies basis functions

basis_list <- list()

coarse <- paste0("s", K, sep = "")

# coarse basis functions
for(k in 1:length(wt[[coarse]])){
  tmp <- wt
  # zero all detail coefficients
  for(i in 1:K) tmp[[paste0("d",i)]] <- rep(0, length(tmp[[paste0("d",i)]]))
  # zero s6 then set one coefficient
  tmp[[coarse]] <- rep(0, length(tmp[[coarse]]))
  tmp[[coarse]][k] <- 1
  # reconstruct
  basis_list[[paste0("s",0, "_",k)]] <- idwt(tmp)
}

# detail basis functions
for(lvl in K:1){
  dname <- paste0("d", lvl)
  for(k in 1:length(wt[[dname]])){
    tmp <- wt
    # zero all coefficients
    for(i in 1:K) tmp[[paste0("d",i)]] <- rep(0, length(tmp[[paste0("d",i)]]))
    tmp[[coarse]] <- rep(0, length(tmp[[coarse]]))
    
    # set one coefficient
    tmp[[dname]][k] <- 1
    
    # reconstruct
    basis_list[[paste0("d",K-lvl,"_",k)]] <- idwt(tmp)
  }
}

name_vec <- names(basis_list)
levels <- as.integer(sub("^[A-Za-z](\\d+).*", "\\1", name_vec))

plot(t, basis_list$d7_100, type="l", main="Detail basis function level 6, index 60")

# Manual reconstrucd7_100# Manual reconstruction using basis functions 
L = 6
manual_rec <- rep(0, length)

# Add coarse
for(k in 1:length(wt[[coarse]])){
  manual_rec <- manual_rec + wt[[coarse]][k] * basis_list[[paste0("s",0, "_",k)]]
}

# Add details
for(lvl in 0:(L-1)){
  dname <- paste0("d",lvl)
  for(k in 1:length(wt[[paste0("d",K-lvl)]])){
    manual_rec <- manual_rec + wt[[paste0("d",K-lvl)]][k] * basis_list[[paste0(dname,"_",k)]]
  }
}

plot(t, f(t), col = "red", type = "l")
lines(t, exp(manual_rec)/(exp(manual_rec)+1), col="purple", lty=4, lwd = 1)

############################ BESOV-LAPLACE PRIOR ###################

setwd("~/Research/BezovLaplacePriors/CLASSIFICATION")
source(file = "wpCN.R")
folder = paste0("~/Research/BezovLaplacePriors/CLASSIFICATION/block")
dir.create(folder)
setwd(folder)
discr <- seq(0,1, length.out = length) #seq(min(covariate_process[loc]), max(covariate_process[loc]), length.out = length)
n_iter <- 20000
# for(exp in 1:1){
exp = "bl"
  setwd("~/Research/BezovLaplacePriors/CLASSIFICATION/block")
  MCMC(exp, n_iter, Laplace = TRUE,
       Y_i, list(X_i),
       as.matrix(discr), 
       beta = 0.08, tau = 1, alpha = 1.5,
       shape = NA, rate = NA, 
       basis_list, L, refl,
       adaptA = TRUE, b_a = 0.8,
       adaptT = TRUE, b_t = 0.8)
    
    name_vec <- names(basis_list)
    levels <- as.integer(sub("^[A-Za-z](\\d+).*", "\\1", name_vec))
    sum(levels<L)
  
    # rho_s = read.table("Post_r_star.csv", sep = ",", fill = TRUE, header=FALSE)
    # mean(rho_s[5000:n_iter,1])
    # plot(rho_s[,1], type = "l")
  
    post_alpha = read.table("Post_alpha.csv", sep = ",", fill = TRUE, header=FALSE)
    plot(post_alpha[,1], type = "l")
    
    tau_post = read.table("Post_tau.csv", sep = ",", fill = TRUE, header=FALSE)
    plot(tau_post[,1], type = "l")
  
    # upload posterior draws for rho
    # post_coeff = read.table("Post_intens.csv", sep = ",", fill = TRUE, header=FALSE)
    # post_coeff <- apply(post_coeff, 2, as.numeric)
    # post_coeff <- apply(post_coeff[seq(5/10*n_iter,n_iter),], 2, function(x){dens <- density(x); dens$x[which.max(dens$y)]})
    # res_mat <- exp(post_coeff %*% t(basis_mat))
    # intensity <- res_mat
    # lines(discr, intensity, col = "blue", lwd=1)
    
    post_coeff = read.table("Post_intens.csv", sep = ",", fill = TRUE, header=FALSE)
    post_coeff <- apply(post_coeff, 2, as.numeric)
    
    d <- 1
    basis_mat <- do.call(cbind, basis_list[1:sum(levels<L)])
    T_mat <- exp(post_coeff[,1:sum(levels<L)] %*% t(basis_mat))
    res_mat <- T_mat / (1 + T_mat)
    intensity <- colMeans(res_mat[seq(5/10*n_iter,n_iter),], na.rm = TRUE)
    plot(discr, f(discr), type = "l")
    smoothed <- kernsm(intensity, h = 2, kern = "Gaussian", m = 0, nsector = 1, sector = 1,
                       symmetric = TRUE, unit = c("SD","FWHM"))@yhat
    
    lines(discr, intensity, col = "blue", lwd=1)
    upper = apply(res_mat[seq(5/10*n_iter,n_iter),], 2, quantile, probs = 0.95, na.rm = TRUE)
    upper <- kernsm(upper, h = 2, kern = "Gaussian", m = 0, nsector = 1, sector = 1,
                                symmetric = TRUE, unit = c("SD","FWHM"))@yhat
    
    lower = apply(res_mat[seq(5/10*n_iter,n_iter),], 2, quantile, probs = 0.05, na.rm = TRUE)
    lower <- kernsm(lower, h = 2, kern = "Gaussian", m = 0, nsector = 1, sector = 1,
                                symmetric = TRUE, unit = c("SD","FWHM"))@yhat
    
    polygon(c(discr, rev(discr)), c(upper, rev(lower)), col = rgb(0, 0, 1, alpha = 0.2), border = NA)

    
    L2_bay_exp[i,exp]<- sqrt(sum((intensity - rho(discr))^2)/length(discr))
    L2_bay_rel_exp[i,exp]<- sqrt(sum((intensity - rho(discr))^2)/(sum(rho(discr)^2)))
  # } 

# Avarege L2 errros (and sd) as in Table 1 
funcs <- list(mean = mean, sd = sd)
result <- lapply(funcs, function(f) apply(L2_bay_exp, 1, f, na.rm = TRUE))
print(paste(round(result$mean,3), "(", round(result$sd,3), ")&"))

result <- lapply(funcs, function(f) apply(L2_bay_rel_exp, 1, f, na.rm = TRUE))
print(paste(round(result$mean,3), "(", round(result$sd,3), ")&"))

############################ GP PRIOR ###################

setwd("~/Research/BezovLaplacePriors/CLASSIFICATION")
source(file = "pCN.R")
folder = paste0("~/Research/BezovLaplacePriors/CLASSIFICATION/block")
dir.create(folder)
setwd(folder)
discr <- seq(0,1, length.out = 256) #seq(min(covariate_process[loc]), max(covariate_process[loc]), length.out = length)
n_iter <- 20000
# for(exp in 1:1){
exp = "bl"
setwd("~/Research/BezovLaplacePriors/CLASSIFICATION/block")
Adapt_pCN(exp, n_iter,
         Y_i, list(X_i),
         as.matrix(discr), exponential_cov,
         beta = 0.08, gamma1 = 1, gamma2 = 2,
         shape = NA, rate = NA)

ls_post = read.table("Post_ls.csv", sep = ",", fill = TRUE, header=FALSE)
plot(ls_post[,1], type = "l")

gs = read.table("Post_intens.csv", sep = ",", fill = TRUE, header=FALSE)
gs <- apply(gs, 2, as.numeric)
post_mean <- colMeans(gs[seq(5/10*dim(gs)[1],dim(gs)[1]),],na.rm = TRUE)

plot(discr, f(discr), col = "red", type = "l", ylim = c(0,1))
lines(discr, post_mean, col = "blue", lwd=1)

upper_g = apply(gs[seq(5/10*n_iter,n_iter),], 2, quantile, probs = 0.95, na.rm = TRUE)
lower_g = apply(gs[seq(5/10*n_iter,n_iter),], 2, quantile, probs = 0.05, na.rm = TRUE)
polygon(c(discr, rev(discr)), c(upper_g, rev(lower_g)), col = rgb(1, 0, 0, alpha = 0.2), border = NA)


#################### GGPLOT 1D POSTERIOR #######################################


plot_list <-list()

rug_0 <- X_i[which(1-Y_i==1)]
rug_1 <- X_i[which(1-Y_i==0)]


plot_list[[3]] <- 
  ggplot(data.frame(x=discr, y=f(discr)), aes(x = x, y = y)) +
  geom_line(linetype = "solid", color = "black", size = 1) +
  theme_minimal(base_family = "sans") +  # Clean white background
  theme(
    panel.grid.major = element_line(color = "gray80"),
    panel.grid.minor = element_line(color = "gray90"),
    text = element_text(color = "black")
  ) + labs(x = expression(x), y = expression(f(x))) + 
  geom_rug(data = data.frame(x = rug_0, y = 0), sides = "b") +
  geom_rug(data = data.frame(x = rug_1, y = 1), sides = "t") +
  geom_line(data = data.frame(x=discr, y=smoothed), mapping = aes(x = x, y = y),
            color = "dodgerblue3", size = 1) +
  geom_ribbon(data = data.frame(
    x = discr, y2 = upper, y1 = lower, y=smoothed), 
    mapping = aes(x = x, ymin = y1, y = smoothed, ymax = y2),
              fill = "dodgerblue3", alpha = 0.2) +
  geom_line(data = data.frame(x=t, y=post_mean), mapping = aes(x = x, y = y),
            color = "seagreen4", size = 1) +
  geom_ribbon(data = data.frame(x = t, y2 = upper_g, y1 = lower_g, y=post_mean), mapping = aes(x = x, ymin = y1, y = post_mean, ymax = y2),
              fill = "seagreen4", alpha = 0.2)

plot_list[[1]]$layers <- c(geom_line(data.frame(x=t, y=rho(t)), mapping = aes(x = x, y = y), linetype = "solid", color = "black", size = 1),
                           plot_list[[1]]$layers)

combined_plot <- wrap_plots(plot_list, nrow = 1)
combined_plot


#################### DEFINITION OF 2-DIMENSIONAL COVARIATE PROCESS ###########################

X1_i <- X_i
X2_i <- runif(n, 0, 1)
plot(X1_i, X2_i)

#################### BIVARIATE INTENSITY FUNCTIONS #############################

# Choose among next 3 functions 
# isotropic double bump function
{
  rho1 <- function(z1, z2){
    1/4 * dmsn(cbind(z1, z2), xi=c(0.4, 0.6), Omega = diag(0.05, nrow = 2), alpha = c(3,-2), tau=1, dp=NULL, log=FALSE)
  }
  rho2 <- function(z1, z2){
    0 * dmsn(cbind(z1, z2), xi=c(0.3, 0.8), Omega = diag(0.03, nrow = 2), alpha = c(-1,-1), tau=0, dp=NULL, log=FALSE)
  }
  f2d <- function(z1, z2){
    pmax(0, rho1(z1,z2))
  }
  integrate2d(f2d)
}

# monotonic slope function 
{
 f1 <- function(z1, z2){
    6 * dmsn(cbind(z1, z2), xi=c(0.3, 0.3), Omega = diag(0.5, nrow = 2), alpha = c(-1, -1), tau=1, dp=NULL, log=FALSE)
  }
  f2d <- function(z1, z2){
    100/0.465 * pmax(0, 2 - f1(z1,z2))
  }
  integrate2d(f2d)
}


# 2D block 
{
  K2d <- function(t1, t2, s1, s2){
    (1 + sign(t1))/2 * (1 + sign(t2))/2 * (1 - sign(s1))/2 * (1 -sign(s2))/2
  }
  t1_j <- c(0.1)#c(0.1, 0.6)
  t2_j <- c(0.1)#c(0.2, 0.5)
  s1_j <- c(0.5)#c(0.3, 0.8)
  s2_j <- c(0.5)#c(0.5, 0.8)
  a_j  <- c(0.8)#c(4, -3)
  
  f2d <- Vectorize(function(x, y) {
    sum(sapply(1:length(a_j), function(j) {
        a_j[j] * (0.05 + K2d(x - t1_j[j], y - t2_j[j], x - s1_j[j], y - s2_j[j]))
    }))
  })
}

# plot of true intensity
K = 7
exp_cov <- expand.grid(x = seq(0,1, length.out = 2**K), 
            y = seq(0,1, length.out = 2**K))
rho_imag <- im(matrix(f2d(exp_cov$x,exp_cov$y),
                      sqrt(length(exp_cov$x)), sqrt(length(exp_cov$x)), byrow = TRUE),
               xrange = c(min(exp_cov$x),max(exp_cov$x)), yrange = c(min(exp_cov$y),max(exp_cov$y)))
plot(rho_imag, axes=TRUE, main = "Rho function", xlab = "First covariate", 
     ylab = "Second covariate")


#################### POINT PATTERN GENERATION #############################

Y_i <- rbinom(n, 1, prob = f2d(X1_i,X2_i))
points(X1_list[[56]], X2_list[[56]], col = ifelse(Y2_list[[56]] == 0, "cyan", "red"), pch = 19, cex = 0.4)


#################### 2D WAVELET BASIS CONSTRUCTION #########################

refl=FALSE
#family = "DaubExPhase" and "DaubLeAsymm".
wd2d_obj <- imwd(rho_imag$v, filter.number=1, family="DaubExPhase", type="wavelet",
                 bc= ifelse(refl, "symmetric", "periodic"), RetFather=FALSE, verbose=FALSE)

recon_img <- imwr.imwd(wd2d_obj)

image(rho_imag, col=gray(0:255/255), main="Original")
image(im(recon_img), col=gray(0:255/255), main="Reconstructed")

d2_basis_list <- list()

coarse <- "w0Lconstant"

for(k in 1:length(wd2d_obj[[coarse]])){
  tmp <- wd2d_obj
  # zero all detail coefficients
  for(i in 0:(K-1)){
    D <- length(tmp[[paste0("w", i, "L1")]])
    tmp[[paste0("w", i, "L1")]] <- rep(0, D)
    tmp[[paste0("w", i, "L2")]] <- rep(0, D)
    tmp[[paste0("w", i, "L3")]] <- rep(0, D)
  } 
  # zero coarse then set one coefficient
  tmp[[coarse]] <- rep(0, D)
  tmp[[coarse]][k] <- 1
  # reconstruct
  d2_basis_list[[paste(coarse,k, sep = "_")]] <-  imwr.imwd(tmp)
}

for(lvl in 0:(K-1)){
  dname1 <- paste0("w", lvl, "L1")
  dname2 <- paste0("w", lvl, "L2")
  dname3 <- paste0("w", lvl, "L3")
  for(k in 1:length(wd2d_obj[[dname1]])){
    tmp <- wd2d_obj
    # zero all coefficients
    for(i in 0:(K-1)){
      D <- length(tmp[[paste0("w", i, "L3")]])
      tmp[[paste0("w", i, "L1")]] <- rep(0, D)
      tmp[[paste0("w", i, "L2")]] <- rep(0, D)
      tmp[[paste0("w", i, "L3")]] <- rep(0, D)
    } 
    
    tmp[[coarse]] <- rep(0, D)
    # browser()
    # set one coefficient
    tmp1 <- tmp
    tmp2 <- tmp
    tmp3 <- tmp
    
    tmp1[[dname1]][k] <- 1
    tmp2[[dname2]][k] <- 1
    tmp3[[dname3]][k] <- 1
    
    # reconstruct
    d2_basis_list[[paste0(dname1,"_",k)]] <- imwr.imwd(tmp1)
    d2_basis_list[[paste0(dname2,"_",k)]] <- imwr.imwd(tmp2)
    d2_basis_list[[paste0(dname3,"_",k)]] <- imwr.imwd(tmp3)
  }
}

#8. Manual reconstruction using basis functions 
L = 5
manual_rec <- matrix(0, 2**K, 2**K)

# Add coarse
for(k in 1:length(wd2d_obj[[coarse]])){
  manual_rec <- manual_rec + wd2d_obj[[coarse]][k] * d2_basis_list[[paste0(coarse, "_",k)]]
}

# Add details
for(lvl in 0:(L-1)){
  # browser()
  dname1 <- paste0("w", lvl, "L1")
  dname2 <- paste0("w", lvl, "L2")
  dname3 <- paste0("w", lvl, "L3")
  for(k in 1:length(wd2d_obj[[dname1]])){
    manual_rec <- manual_rec + wd2d_obj[[dname1]][k] * d2_basis_list[[paste0(dname1,"_",k)]]
    manual_rec <- manual_rec + wd2d_obj[[dname2]][k] * d2_basis_list[[paste0(dname2,"_",k)]]
    manual_rec <- manual_rec + wd2d_obj[[dname3]][k] * d2_basis_list[[paste0(dname3,"_",k)]]
  }
}

image(im(d2_basis_list$w2L3_100,
         xrange = c(min(exp_cov$x),max(exp_cov$x)), yrange = c(min(exp_cov$y),max(exp_cov$y)))
      , col=gray(0:255/255), main="Manual Reconstructed")

image(im(manual_rec,
      xrange = c(min(exp_cov$x),max(exp_cov$x)), yrange = c(min(exp_cov$y),max(exp_cov$y)))
      , col=gray(0:255/255), main="Manual Reconstructed")

###################### BAYESIAN ANALYSIS ###################

setwd("~/Research/BezovLaplacePriors/CLASSIFICATION")
source(file = "wpCN.R")
folder = paste0("~/Research/BezovLaplacePriors/CLASSIFICATION/bump")
dir.create(folder)
setwd(folder)
discr <- expand.grid(x = seq(0,1,length.out = 128), 
                     y = seq(0,1,length.out = 128))
n_iter <- 20000
# for(exp in 1:1){
exp = "skn"
setwd("~/Research/BezovLaplacePriors/CLASSIFICATION/bump")
MCMC(exp, n_iter, Laplace = TRUE,
     Y_i, list(X1_i, X2_i),
     as.matrix(discr),  
     beta = 0.4, tau = 20, alpha = 0.5,
     shape = NA, rate = NA, 
     d2_basis_list, L, refl,
     adaptA = TRUE, b_a = 0.4,
     adaptT = TRUE, b_t = 0.8)

post_alpha = read.table("Post_alpha.csv", sep = ",", fill = TRUE, header=FALSE)
plot(post_alpha[c(1:n_iter),1], type = "l")

tau_post = read.table("Post_tau.csv", sep = ",", fill = TRUE, header=FALSE)
plot(tau_post[,1], type = "l")

name_vec <- names(d2_basis_list)
levels <- as.integer(sub("^[A-Za-z](\\d+).*", "\\1", name_vec))
d <- 2
basis_mat <- sapply(d2_basis_list[1:sum(levels<L)], function(M) as.vector(M))  


# upload posterior draws for rho
post_coeff = read.table("Post_intens.csv", sep = ",", fill = TRUE, header=FALSE)
post_coeff <- apply(post_coeff, 2, as.numeric)
# post_coeff <- apply(post_coeff[seq(5/10*n_iter,n_iter),], 2, function(x){dens <- density(x); dens$x[which.max(dens$y)]})
T_mat <- exp(post_coeff[seq(5/10*n_iter,n_iter), 1:sum(levels<L)] %*% t(basis_mat))

# res_mat <- T_mat 
res_mat <- colMeans(T_mat)

intensity <- res_mat / (1 + res_mat)


# post_coeff = read.table("Post_intens.csv", sep = ",", fill = TRUE, header=FALSE)
# post_coeff <- apply(post_coeff, 2, as.numeric)
# res_mat <- exp(post_coeff %*% t(basis_mat))


intensity_im <- as.im(matrix(intensity, nrow = sqrt(dim(discr)[1]), byrow = TRUE),
                      xrange = c(min(exp_cov$x),max(exp_cov$x)), yrange = c(min(exp_cov$y),max(exp_cov$y)))

smooth_im <- Smooth(intensity_im,sigma = 0.02)

image(intensity_im, main="Posterior mean")

# Avarege L2 errros (and sd) as in Table 2
funcs <- list(mean = mean, sd = sd)
result_rel <- lapply(funcs, function(f) apply(L2_2dbay_rel_exp, 1, f, na.rm = TRUE))
print(paste(round(result_rel$mean,2), "(", round(result_rel$sd,2), ")&"))
result <- lapply(funcs, function(f) apply(L2_2dbay_exp, 1, f, na.rm = TRUE))
print(paste(round(result$mean,2), "(", round(result$sd,2), ")&"))
  

#################### Figure 3: functional estimates ################################ 
plot_list2 <- list()
window <- owin(c(0,1), c(0,1))

img_df <- data.frame(value = as.vector(smooth_im$v))
img_df$x <- gridcentres(window, nx = 128, ny = 128)$y
img_df$y <- gridcentres(window, nx = 128, ny = 128)$x

plot_list2[[1]] <-
  ggplot() +
  geom_raster(data = img_df, aes(x = x, y = y, fill = value)) +  
  scale_fill_gradientn(colors = c("darkblue", "mediumblue", "deeppink3", "deeppink3", "darkgoldenrod1"), 
                       name = expression(rho(z)), limits = c(0, 1))+ # , limits = c(0, 55)
  coord_fixed() +  # Keeps aspect ratio correct
  theme_minimal() + 
  labs(x = expression(x[1]), y = expression(x[2])) +
  theme(text = element_text(size = 11),            # Base font size
        axis.title = element_text(size = 13),      # Axis titles
        axis.text  = element_text(size = 11))  + theme(legend.position = "none")

# add ground truth 
img_df <- data.frame(value = as.vector(rho_imag$v))
img_df$x <- gridcentres(window, nx = 128, ny = 128)$y
img_df$y <- gridcentres(window, nx = 128, ny = 128)$x

plot_list2[[4]] <- ggplot(img_df, aes(x = x, y = y, fill = value)) +
  geom_raster() +  
  scale_fill_gradientn(colors = c("darkblue","mediumblue", "deeppink3", "deeppink3", "darkgoldenrod1"),  
                       name = expression(f(x)), limits = c(0, 1))+
  coord_fixed() +  # Keeps aspect ratio correct
  theme_minimal() + 
  labs(x = expression(x[1]), y = expression(x[2])) +
  theme(text = element_text(size = 11),            # Base font size
        axis.title = element_text(size = 13),      # Axis titles
        axis.text  = element_text(size = 11)) 


combined_plot_gp <- wrap_plots(plot_list2, nrow = 1)
combined_plot_gp

#################### TRIANGULAR MESH CONSTRUCTION #################################

# convex hull as whole domain 
points <- matrix(c(0,0,0,1,1,1,1,0), ncol = 2, byrow = T)
conv_hull <- chull(points)
conv_hull <- rev(c(conv_hull, conv_hull[1]))
poly_win <- owin(poly = list(x = points[,1][conv_hull], y = points[,2][conv_hull]))

# triangular tesseletion of the convex hull with maximum volume a = 0.0014

tri_tess <- RTriangle::pslg(P = cbind(poly_win$bdry[[1]]$x, poly_win$bdry[[1]]$y))
mesh <- RTriangle::triangulate(tri_tess, a = 0.002, j = TRUE)  #Y = TRUE, D = TRUE # smaller 'a' = finer mesh
triangle_centroids <- t(apply(mesh$T, 1, function(tri_idx) {
  colMeans(mesh$P[tri_idx, ])
}))

triangle_area <- function(a, b, c) {
  0.5 * abs((b[1] - a[1]) * (c[2] - a[2]) - (c[1] - a[1]) * (b[2] - a[2]))
}
triangle_area <- apply(mesh$T, 1, function(tri) {
  a <- mesh$P[tri[1], ]
  b <- mesh$P[tri[2], ]
  c <- mesh$P[tri[3], ]
  triangle_area(a, b, c)
})

plot(mesh, asp = 1, main = "Uniform Triangular Tessellation of Convex Hull")
vertices <- mesh$P
extremes <- mesh$P[mesh$PB==1,]
colnames(extremes) <- c("x", "y")
colnames(vertices) <- c("x", "y")

# Convert to data frame for plotting
triangles_df <- as.data.frame(do.call(rbind, lapply(1:nrow(mesh$T), function(i) {
  tri <- mesh$T[i, ]  # Indices of the triangle's 3 vertices
  coords <- mesh$P[tri, ]  # Get x, y coords of those vertices
  
  # Add triangle ID and ensure polygons are closed
  data.frame(
    triangle_id = i,
    x = c(coords[, 1], coords[1, 1]),  # close the triangle
    y = c(coords[, 2], coords[1, 2])
  )
})))

####################### GP PRIOR ##########################

setwd("~/Research/BezovLaplacePriors/CLASSIFICATION")
source(file = "pCN.R")
folder = paste0("~/Research/BezovLaplacePriors/CLASSIFICATION/bump")
dir.create(folder)
setwd(folder)
discr <- expand.grid(x = seq(0,1,length.out = 128), 
                     y = seq(0,1,length.out = 128))
n_iter <- 20000
# for(exp in 1:1){
exp = "skn"
setwd("~/Research/BezovLaplacePriors/CLASSIFICATION/bump")

Adapt_pCN(exp, n_iter,
          Y_i, list(X1_i, X2_i),
          as.matrix(vertices), exponential_cov,
          beta = 0.2, gamma1 = 1, gamma2 = 2,
          shape = NA, rate = NA)

gs_m = read.table("Post_intens.csv", sep = ",", fill = TRUE, header=FALSE)
gs_m <- apply(gs_m, 2, as.numeric)
pp <- ppp(x = vertices[,1], y = vertices[,2],
          marks = colMeans(gs_m[seq(5/10 * (dim(gs_m)[1]), dim(gs_m)[1]),],na.rm = TRUE), window = owin(poly_win))
post_mean_m <- Smooth(pp, kernel = "gaussian", dimyx = c(128, 128), method = "pwl")

plot(post_mean_m)    

#################### Figure 3: functional estimates ################################ 
# plot_list2 <- list()

img_df <- data.frame(value = as.vector(post_mean_m$v))
img_df$x <- exp_cov$y
img_df$y <- exp_cov$x

plot_list2[[3]] <-
  ggplot() +
  geom_raster(data = img_df, aes(x = x, y = y, fill = value)) +  
  scale_fill_gradientn(colors = c("darkblue","mediumblue", "deeppink3", "deeppink3", "darkgoldenrod1"),  
                       name = expression(f(x)), limits = c(0, 1))+
  coord_fixed() +  # Keeps aspect ratio correct
  theme_minimal() + 
  labs(x = expression(x[1]), y = expression(x[2])) +
  theme(text = element_text(size = 11),            # Base font size
        axis.title = element_text(size = 13),      # Axis titles
        axis.text  = element_text(size = 11)) + theme(legend.position = "none")
  