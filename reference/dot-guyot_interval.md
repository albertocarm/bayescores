# One Interval of Guyot's Algorithm

Steps 2 and 3 of Guyot et al. (2012) for one interval. The censored
patients are spread evenly over the interval. The number of events at
each point of the curve is then calculated against the reconstructed
Kaplan-Meier estimate at the last event (equation 6 of the article), not
against the previous digitized point, so that rounding errors do not add
up.

## Usage

``` r
.guyot_interval(n_cens, n_lo, t_lo, t_hi, times, surv, km, eps = 1e-06)
```

## Arguments

- n_cens:

  (\`integer\`)  
  Number of censored patients in the interval.

- n_lo:

  (\`integer\`)  
  Number at risk at the start of the interval.

- t_lo, t_hi:

  (\`numeric\`)  
  Start and end of the interval.

- times, surv:

  (\`numeric\`)  
  Points of the digitized curve in the interval.

- km:

  (\`numeric\`)  
  Reconstructed survival at the last event before \`t_lo\`.

- eps:

  (\`numeric\`)  
  A small epsilon value for numerical comparisons.

## Value

A list containing: \`cens\` (censored patients before each point, and
after the last one), \`d\` (events at each point), \`n_end\` (patients
left at the end of the interval) and \`km\` (reconstructed survival at
the last event).
