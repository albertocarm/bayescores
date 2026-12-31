# Find the Number Censored in an Interval

Step 4 of Guyot et al. (2012), and step 8 for the last interval. The
first guess is changed by the difference \`gap\` until the difference is
0. If no number fits exactly, the next smaller one is used.

## Usage

``` r
.fit_censored(n_cens, n_max, run, gap)
```

## Arguments

- n_cens:

  (\`integer\`)  
  First guess of the number censored.

- n_max:

  (\`integer\`)  
  Largest possible number censored.

- run:

  (\`function\`)  
  Runs the interval for a given number censored.

- gap:

  (\`function\`)  
  Difference that has to become 0. A larger number censored makes it
  smaller.

## Value

The result of \`run\` for the number censored that was found.
