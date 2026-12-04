# rioja CONISS ordered-clustering cross-check

- Package: rioja 1.0.7
- Method: `rioja::chclust(dist(x), method = "coniss")`
- Input: same 5 cm smoothed, robust-z proxy matrix used by the custom ordered partition.
- Comparison cut: k = 5, matching the custom BIC-selected ordered partition.

## rioja model summary

# A tibble: 7 × 7
  source           k n_depths n_variables   sse     bic boundary_depths         
  <chr>        <dbl>    <dbl>       <dbl> <dbl>   <dbl> <chr>                   
1 rioja_CONISS     2     2367           7 9356.  -9323. 72.60                   
2 rioja_CONISS     3     2367           7 4468. -21491. 72.60; 105.00           
3 rioja_CONISS     4     2367           7 3260. -26637. 47.45; 72.60; 105.00    
4 rioja_CONISS     5     2367           7 2897. -28515. 47.45; 72.60; 105.00; 1…
5 rioja_CONISS     6     2367           7 2732. -29409. 47.45; 53.70; 72.60; 10…
6 rioja_CONISS     7     2367           7 2608. -30098. 41.70; 47.45; 53.70; 72…
7 rioja_CONISS     8     2367           7 2471. -30917. 41.70; 47.45; 53.70; 72…

## Boundaries nearest 72 m

# A tibble: 6 × 8
  source            k regime start_depth_m end_depth_m n_depths boundary_depth_m
  <chr>         <dbl>  <dbl>         <dbl>       <dbl>    <dbl>            <dbl>
1 custom_order…     5      3          72.5       105.       650             72.5
2 custom_order…     5      2          45.5        72.4      540             45.5
3 custom_order…     5      4         105         115.       195            105  
4 rioja_CONISS      5      3          72.6       105.       648             72.6
5 rioja_CONISS      5      2          47.4        72.6      503             47.4
6 rioja_CONISS      5      4         105         117.       233            105  
# ℹ 1 more variable: distance_to_72_m <dbl>

## Interpretation

This cross-check uses an established stratigraphically constrained clustering implementation (CONISS). It should be read as an independent package-based check on whether a regime boundary occurs near the 72-73 m interval.
