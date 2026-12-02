# amador2024_criteria() uses the thresholds of Amador et al. (2024)

    Code
      print(s)
    Output
      <cosmet_criteria> Amador et al. (2024): macroinvertebrates
      a. significant effect in a single direction
      b. minimum abundance: 3 individuals/sample
      c. monotonic means: yes (tolerance 0)
      d. no effect before the application: yes

# criterion b takes one threshold per taxon

    Code
      print(crit)
    Output
      <cosmet_criteria> Amador et al. (2024): microzooplankton and macrozooplankton
      a. significant effect in a single direction
      b. minimum abundance: 10 individuals/L for microzooplankton (2 taxa) and 3 for macrozooplankton (2 taxa)
      c. monotonic means: yes (tolerance 0)
      d. no effect before the application: yes

# thresholds per taxon are checked

    Code
      print(noec_criteria(min_abundance = c(Polyarthra = 10, Ciclopoida = 3)))
    Output
      <cosmet_criteria> given by the user
      a. significant effect in a single direction
      b. minimum abundance: from 3 to 10 (unit of the data), one per taxon (2 taxa)
      c. monotonic means: not applied
      d. no effect before the application: not applied

# noec_table() lays out one row per taxon and one column per time

    Code
      print(noec)
    Output
      <meso_noec> from Williams' test (direction: both, alpha = 0.05)
      Criteria: none (significant effect only)
      Status: ok 2
      Effects detected: 1; selected: 1
      Selected NOECs (concentration unit of the data):
        taxon   -7  7
       Cloeon <NA> 1↓

