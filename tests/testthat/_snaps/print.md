# splm print output is unchanged (point-referenced, default)

    Code
      print(spmod)
    Output
      
      Call:
      splm(formula = z ~ water + tarp, data = caribou, spcov_type = "exponential", 
          xcoord = x, ycoord = y)
      
      
      Coefficients (fixed):
      (Intercept)       waterY     tarpnone    tarpshade  
          2.05015     -0.08337      0.08005      0.28663  
      
      
      Coefficients (exponential spatial covariance):
            de        ie     range  
       0.10583   0.02243  17.83156  
      

---

    Code
      print(summary(spmod))
    Output
      
      Call:
      splm(formula = z ~ water + tarp, data = caribou, spcov_type = "exponential", 
          xcoord = x, ycoord = y)
      
      Residuals:
           Min       1Q   Median       3Q      Max 
      -0.41315 -0.20776 -0.11231  0.02922  0.45423 
      
      Coefficients (fixed):
                  Estimate Std. Error       df t value Pr(>|t|)   
      (Intercept)  2.05015    0.30224  0.01173   6.783   0.9450   
      waterY      -0.08337    0.06443 22.38897  -1.294   0.2089   
      tarpnone     0.08005    0.07749 20.25500   1.033   0.3138   
      tarpshade    0.28663    0.07656 18.74698   3.744   0.0014 **
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
      
      Pseudo R-squared: 0.3972
      
      Coefficients (exponential spatial covariance):
            de       ie    range 
       0.10583  0.02243 17.83156 

# splm print output is unchanged (anisotropy shown)

    Code
      print(spmod)
    Output
      
      Call:
      splm(formula = z ~ water + tarp, data = caribou, spcov_type = "exponential", 
          xcoord = x, ycoord = y, anisotropy = TRUE)
      
      
      Coefficients (fixed):
      (Intercept)       waterY     tarpnone    tarpshade  
          2.05750     -0.12281      0.06729      0.26744  
      
      
      Coefficients (exponential spatial covariance):
             de         ie      range     rotate      scale  
      6.057e-02  6.057e-06  4.503e+00  1.081e+00  2.426e-01  
      

# splm print output is unchanged (none/ie collapse)

    Code
      print(spmod)
    Output
      
      Call:
      splm(formula = z ~ water + tarp, data = caribou, spcov_type = "none")
      
      
      Coefficients (fixed):
      (Intercept)       waterY     tarpnone    tarpshade  
           1.9600      -0.0352       0.0497       0.2509  
      
      
      Coefficients (none spatial covariance):
           ie  
      0.03635  
      

# spautor print output is unchanged (de/range only)

    Code
      print(spmod)
    Output
      
      Call:
      spautor(formula = y ~ x, data = exdata_poly, spcov_type = "car", 
          estmethod = "reml")
      
      
      Coefficients (fixed):
      (Intercept)            x  
          -0.1579      -0.1314  
      
      
      Coefficients (car spatial covariance):
          de   range  
      3.8458  0.1481  
      

---

    Code
      print(summary(spmod))
    Output
      
      Call:
      spautor(formula = y ~ x, data = exdata_poly, spcov_type = "car", 
          estmethod = "reml")
      
      Residuals:
          Min      1Q  Median      3Q     Max 
      -1.5263 -0.7825 -0.0775  0.6407  2.2922 
      
      Coefficients (fixed):
                  Estimate Std. Error      df t value Pr(>|t|)
      (Intercept)  -0.1579     0.1459  5.9965  -1.082    0.321
      x            -0.1314     0.1237 46.6492  -1.062    0.294
      
      Pseudo R-squared: 0.02343
      
      Coefficients (car spatial covariance):
          de  range 
      3.8458 0.1481 

# spautor print output is unchanged (de/ie/range/extra all present)

    Code
      print(spmod)
    Output
      
      Call:
      spautor(formula = y ~ x, data = exdata_Upoly, spcov_type = "car", 
          estmethod = "reml")
      
      
      Coefficients (fixed):
      (Intercept)            x  
          -0.0900      -0.1035  
      
      
      Coefficients (car spatial covariance):
          de   range   extra  
      4.2151  0.3173  0.5812  
      

---

    Code
      print(summary(spmod))
    Output
      
      Call:
      spautor(formula = y ~ x, data = exdata_Upoly, spcov_type = "car", 
          estmethod = "reml")
      
      Residuals:
           Min       1Q   Median       3Q      Max 
      -1.57759 -0.85906  0.02955  0.63673  2.21781 
      
      Coefficients (fixed):
                  Estimate Std. Error      df t value Pr(>|t|)
      (Intercept)  -0.0900     0.1746  6.7387  -0.515    0.623
      x            -0.1035     0.1375 41.3908  -0.752    0.456
      
      Pseudo R-squared: 0.01316
      
      Coefficients (car spatial covariance):
          de  range  extra 
      4.2151 0.3173 0.5812 

# spglm print output is unchanged

    Code
      print(spmod)
    Output
      
      Call:
      spglm(formula = y_pois ~ x, family = "poisson", data = exdata, 
          spcov_type = "exponential", xcoord = xcoord, ycoord = ycoord)
      
      
      Coefficients (fixed):
      (Intercept)            x  
           0.7372       0.0630  
      
      
      Coefficients (exponential spatial covariance):
          de      ie   range  
      0.2709  0.0001  0.2118  
      
      
      Coefficients (Dispersion for poisson family):
      dispersion  
               1  
      

---

    Code
      print(summary(spmod))
    Output
      
      Call:
      spglm(formula = y_pois ~ x, family = "poisson", data = exdata, 
          spcov_type = "exponential", xcoord = xcoord, ycoord = ycoord)
      
      Deviance Residuals:
           Min       1Q   Median       3Q      Max 
      -1.83168 -0.67884 -0.09117  0.42698  1.34117 
      
      Coefficients (fixed):
                  Estimate Std. Error z value Pr(>|z|)    
      (Intercept)  0.73716    0.10899   6.763 1.35e-11 ***
      x            0.06300    0.08241   0.764    0.445    
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
      
      Pseudo R-squared: 0.007078
      
      Coefficients (exponential spatial covariance):
          de     ie  range 
      0.2709 0.0001 0.2118 
      
      Coefficients (Dispersion for poisson family):
      dispersion 
               1 

# spgautor print output is unchanged (de/ie/range/extra all present)

    Code
      print(spmod)
    Output
      
      Call:
      spgautor(formula = abs(y) ~ x, family = "Gamma", data = exdata_Upoly, 
          spcov_type = "car", estmethod = "reml")
      
      
      Coefficients (fixed):
      (Intercept)            x  
         -0.26235      0.01073  
      
      
      Coefficients (car spatial covariance):
             de      range      extra  
      9.663e-03  8.738e-01  9.202e-06  
      
      
      Coefficients (Dispersion for Gamma family):
      dispersion  
           1.637  
      

---

    Code
      print(summary(spmod))
    Output
      
      Call:
      spgautor(formula = abs(y) ~ x, family = "Gamma", data = exdata_Upoly, 
          spcov_type = "car", estmethod = "reml")
      
      Deviance Residuals:
          Min      1Q  Median      3Q     Max 
      -1.9559 -0.7188 -0.1259  0.4029  1.1949 
      
      Coefficients (fixed):
                  Estimate Std. Error z value Pr(>|z|)  
      (Intercept) -0.26235    0.11952  -2.195   0.0282 *
      x            0.01073    0.10831   0.099   0.9211  
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
      
      Pseudo R-squared: 0.0001923
      
      Coefficients (car spatial covariance):
             de     range     extra 
      9.663e-03 8.738e-01 9.202e-06 
      
      Coefficients (Dispersion for Gamma family):
      dispersion 
           1.637 

