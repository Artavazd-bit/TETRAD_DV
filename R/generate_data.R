# data generating function; normal and non-normal. 
# if non-normal then the skewness and kurtosis values are used. 

generate_data <- function(n, 
                          population_model,
                          datatype = c("normal", "nonnormal", "vita"), 
                          skewness = NULL, 
                          kurtosis = NULL,
                          vine = NULL) {
  datatype = match.arg(datatype)
  
  if(datatype == "normal"){
    return(lavaan::simulateData(
      model = population_model,
      sample.nobs = n,
      empirical = FALSE, 
      kurtosis = NULL,
      skewness = NULL
    ))
  }
  
  if(datatype == "vita"){
    out <- rvinecopulib::rvine(n, vine$vine)
    out <- as.data.frame(sweep(out, 2, vine$scale, "*"))
    colnames(out) <- vine$names
    return(out)
  }
  
  fit <- lavaan::sem(population_model, do.fit = FALSE)
  popcov <- lavaan::lavInspect(fit, "implied")$cov
  
  res <- covsim::rPLSIM(
    N = n,
    sigma.target = popcov,
    skewness = skewness,
    excesskurtosis = kurtosis,
    numsegments = 8,
    reps = 1,
    verbose = FALSE
  )
  out <- as.data.frame(res[1][1])
  colnames(out) <- colnames(popcov)
  out
}
