# fit_kinetics() fits the simulated whole-system decline

    Code
      print(k)
    Output
      <meso_kinetics>
      parent in water + sediment; models SFO, FOMC, DFOP; one fit per treatment and application period
      
      treated period 1 (application at 0)
       model chi2 err % t-test p DT50 (d)          DT90 (d) DT50 for modelling (d)
       SFO   4.95       2e-10    36.3 [31, 42.5]   121      36.3                  
       FOMC  4.51       -        32.6 [26.7, 39.9] 171      51.3                  
       DFOP  2.42       -        31                120      36.3                  
        DFOP: no_uncertainty (no residual degrees of freedom or a singular fit: no intervals)
      
      Intervals: 95 %; chi2 error acceptable below 15 % (FOCUS guidance)

