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
    Output
      # A tibble: 1 x 2,800
        `FSC-H_SSC-H_4_2` `FSC-H_SSC-H_5_2` `FSC-H_SSC-H_5_3` `FSC-H_SSC-H_4_3`
                    <dbl>             <dbl>             <dbl>             <dbl>
      1              2863              1030               829               663
      # ... with 2,796 more variables: `FSC-H_SSC-H_3_2` <dbl>,
      #   `FSC-H_SSC-H_10_10` <dbl>, `FSC-H_SSC-H_3_1` <dbl>,
      #   `FSC-H_SSC-H_4_1` <dbl>, `FSC-H_SSC-H_2_2` <dbl>, `FSC-H_SSC-H_1_1` <dbl>,
      #   `FSC-H_SSC-H_2_1` <dbl>, `FSC-H_SSC-H_1_2` <dbl>, `FSC-H_SSC-H_6_3` <dbl>,
      #   `FSC-H_SSC-H_8_4` <dbl>, `FSC-H_SSC-H_7_4` <dbl>, `FSC-H_SSC-H_7_3` <dbl>,
      #   `FSC-H_SSC-H_10_8` <dbl>, `FSC-H_SSC-H_7_6` <dbl>, `FSC-H_SSC-H_8_6` <dbl>,
      #   `FSC-H_SSC-H_3_3` <dbl>, `FSC-H_SSC-H_5_4` <dbl>, ...

