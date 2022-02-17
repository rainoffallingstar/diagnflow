# use_binning() has the expected output

    Code
      use_binning(ff, dims = 1)
    Output
      # A tibble: 1 x 80
        `FSC-H.1` `FSC-H.2` `FSC-H.3` `FSC-H.4` `FSC-H.5` `FSC-H.6` `FSC-H.7`
            <int>     <int>     <int>     <int>     <int>     <int>     <int>
      1       452       493      1019      3941      1962       297       376
      # ... with 73 more variables: `FSC-H.8` <int>, `FSC-H.9` <int>,
      #   `FSC-H.10` <int>, `SSC-H.1` <int>, `SSC-H.2` <int>, `SSC-H.3` <int>,
      #   `SSC-H.4` <int>, `SSC-H.5` <int>, `SSC-H.6` <int>, `SSC-H.7` <int>,
      #   `SSC-H.8` <int>, `SSC-H.9` <int>, `SSC-H.10` <int>, `FL1-H.1` <int>,
      #   `FL1-H.2` <int>, `FL1-H.3` <int>, `FL1-H.4` <int>, `FL1-H.5` <int>,
      #   `FL1-H.6` <int>, `FL1-H.7` <int>, `FL1-H.8` <int>, `FL1-H.9` <int>,
      #   `FL1-H.10` <int>, `FL2-H.1` <int>, `FL2-H.2` <int>, `FL2-H.3` <int>, ...

---

    Code
      use_binning(ff, dims = 2)
    Message <simpleMessage>
      New names:
      * `` -> ...1
      * `` -> ...2
      * `` -> ...3
      * `` -> ...4
      * `` -> ...5
      * ...
      New names:
      * `` -> ...1
      * `` -> ...2
    Output
      # A tibble: 1 x 2,800
           ``    ``    ``    ``    ``    ``    ``    ``    ``    ``    ``    ``    ``
        <dbl> <dbl> <dbl> <dbl> <dbl> <dbl> <dbl> <dbl> <dbl> <dbl> <dbl> <dbl> <dbl>
      1  2863  1030   829   663   553   524   365   363   270   263   150   143   132
      # ... with 2,787 more variables: `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>,
      #   `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>,
      #   `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>,
      #   `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>,
      #   `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>,
      #   `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>,
      #   `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, `` <dbl>, ...

