# Naive preconditioned Crank–Nicolson algorithm 
library(pracma)
library(cubature)
library(rmutil)
library(purrr)
library(furrr)
library(pals)
library(tictoc)
library(future)
library(future.apply)
library(utils)

# whitening transformation
T_white <- function(x) {
  # -log(2 * (1 - pnorm(|x|))) = -log(2) - log(1 - pnorm) 
  tail_log <- pnorm(abs(x), lower.tail = FALSE, log.p = TRUE)
  sign(x) * (-log(2) - tail_log)
}

zero_if_empty <- function(x) if (length(x) == 0) 0 else x

# likelihood ratio for IPP
lik_ratio <- function(theta_prop, theta_kl, alpha_prop, alpha, tau_prop, tau, Y, Wxi_mat){
  # browser()
  w_new <- exp(theta_prop %*% Wxi_mat)
  w_old <- exp(theta_kl %*% Wxi_mat)
  
  log_ratio <- Y * (log(w_new) - log(1 + w_new)- 
                    log(w_old) + log(1 + w_old)) + 
         (1 - Y) * (-log(1 + w_new) + log(1 + w_old))
  
  return(min(1, exp(sum(log_ratio) + 
                    dexp(alpha_prop, log = TRUE) - dexp(alpha, log = TRUE) + 
                    dexp(tau_prop, log = TRUE) - dexp(tau, log = TRUE)  )))
}


MCMC <- function(run_name, Laplace = T, niter, 
                 Y, X, 
                 discretization,  
                 beta, tau = NULL, alpha = NULL, 
                 shape, rate, 
                 Wavelet_basis, L, refl = FALSE,
                 adaptA = FALSE, b_a = NULL,
                 adaptT = FALSE, b_t = NULL,
                 index_dom = NA, index_loc = NA){
  
  # browser()
  J <- dim(discretization)[1]
  d <- dim(discretization)[2]

  name_vec <- names(Wavelet_basis)
  levels <- as.integer(sub("^[A-Za-z](\\d+).*", "\\1", name_vec))
  coeff <- levels[levels<L]+1
  L_tot <- length(coeff)
  
  # coeff <- c(rep(c(L:1), times = (1+refl)*2^(d*((L:1)-1))*(2^d-1)), rep(1, 1+refl))
  
 
  if (adaptA) {
    alpha <- rexp(1)
  }
  if (adaptT) {
    tau <- rexp(1)
  }
  
  # indices of the discretization closest to the covariate values over the whole observation window
  index_dom <- apply(do.call(cbind, X), 1, 
                     function(w) {which.min(
                      rowSums((discretization -
                      matrix(w, nrow = nrow(discretization), ncol = length(X), byrow = TRUE))^2)
    )
  })
  
  
  Wxi_list <- lapply(Wavelet_basis[1:L_tot], function(w) {w[index_dom]})
  Wxi_mat <- do.call(rbind, Wxi_list)
  
  if(Laplace){
    T_func = T_white
    xi_kl <- rlaplace(L_tot, m = 0, s = 1)
  }else{
    T_func <- function(x){x}
    xi_kl <- rnorm(L_tot, 0, 1)
  }
  # browser()
  
  theta_kl <- tau * coeff^(-d/2-alpha) * T_func(xi_kl)
  # prior_f <- Reduce(`+`, Map(`*`, theta_kl, Wavelet_basis))
  
  N <- length(Y)
  
  # browser()
  folder = paste(run_name, Laplace, refl, N, L, sep = "_")
   # beta, tau , alpha, K-refl, L, sep = "_")
  if(!dir.exists(folder)){
    dir.create(folder)
  }
  setwd(folder)
  
  file.create(description = "Post_intens.csv")
  file.create(description = "Post_alpha.csv")
  file.create(description = "Post_tau.csv")
  
  intens <- file(description = "Post_intens.csv", open = "a")
  alf <- file(description = "Post_alpha.csv", open = "a")
  Ta <- file(description = "Post_tau.csv", open = "a")
  
  # browser()
  Acc <- 0
  Bcc <- 0
  Ccc <- 0
  times <- c()
  for(i in 1:niter){
    # pCN proposal
    start <- proc.time()[3]
    xi_prop <- sqrt(1 - beta^2) * xi_kl + beta * rnorm(L_tot, 0, 1)
    theta_prop <- tau * coeff^(-d/2-alpha) * T_func(xi_prop)
    lr <- lik_ratio(theta_prop, theta_kl,
                    alpha, alpha, tau, tau, Y, Wxi_mat)
    if(runif(1,0,1) < lr){
      xi_kl <- xi_prop 
      theta_kl <- theta_prop
      Acc <- Acc + 1
    }
    
    write.table(t(theta_kl), 
                file = intens, sep=',', append = TRUE, quote = FALSE,
                col.names = FALSE, row.names = FALSE)
    
    # if(identical(link, "lambda")){
    #   I <- sum(1/(1 + exp(- theta_kl[Full_basis] %*% Wz_mat)) * area_per_pixels)
    #   rho_star <- rgamma(1, shape = shape + N, scale = 1/(rate + sum(unlist(I))))
    #   write.table(rho_star, file = rstar, sep=',', append = TRUE, quote = FALSE,
    #               col.names = FALSE, row.names = FALSE)
    # }		
    if(adaptA){
      alpha_new <- alpha + b_a * rnorm(1)
      theta_temp <- tau * coeff^(-d/2-alpha_new) * T_func(xi_kl)
      if(alpha_new > 0){
        lr <- lik_ratio(theta_temp, theta_kl, 
                        alpha_new, alpha, tau, tau, Y, Wxi_mat)
        if(runif(1,0,1) < lr){
        alpha <- alpha_new 
        Bcc <- Bcc + 1
        theta_kl <- theta_temp
        }
      }
    }
    
    write.table(alpha, 
                file = alf, sep=',', append = TRUE, quote = FALSE,
                col.names = FALSE, row.names = FALSE)
    
    if(adaptT){
      tau_new <- tau + b_t * rnorm(1)
      theta_temp <- tau_new * coeff^(-d/2-alpha) * T_func(xi_kl)
      if(tau_new > 0){
        lr <- lik_ratio(theta_temp, theta_kl, 
                        alpha, alpha, tau_new, tau, Y, Wxi_mat)
        if(runif(1,0,1) < lr){
          tau <- tau_new 
          Ccc <- Ccc + 1
          theta_kl <- theta_temp
        }
      }
    }
    
    write.table(tau, 
                file = Ta, sep=',', append = TRUE, quote = FALSE,
                col.names = FALSE, row.names = FALSE)
    
    cat(paste("\rIteration", i, "acc", round(Acc/i, 2), 
                                       round(Bcc/i, 2), 
                                       round(Ccc/i, 2)))
    end <- proc.time()[3]
    times[i] <- end - start
  }
  assign("times", times, envir = .GlobalEnv)
  print(sum(times))
  close(intens)
  close(alf)
  close(Ta)
}
