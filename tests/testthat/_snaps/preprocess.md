# preprocess() produces a S3 object of type diagnFCS

    Code
      tmp <- preprocess(fcs = fcs, directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
        id = "test", "comp")
    Message <simpleMessage>
      Only using functions defined in diagnFlow
      Chosen QC methods: "comp"
      Reading in previously saved cleaned data
    Code
      tib <- generate_mat(fcs = tmp, directory = "/g/huber/users/mammen/proj/diagnFlow/data-raw",
        id = "test", use_methods = "binning", binning_dims = 1, binning_bins = 10,
        verbose = TRUE)
    Message <simpleMessage>
      Only using functions defined in diagnFlow
      Chosen feature extraction methods: "binning"
      Applying method: binning
      Passing parameters 
    Output
      List of 2
       $ dims: num 1
       $ bins: num 10
    Message <simpleMessage>
      Done!
    Code
      tib
    Output
      # A tibble: 110 x 240
         FSC.A.1 FSC.A.2 FSC.A.3 FSC.A.4 FSC.A.5 FSC.A.6 FSC.A.7 FSC.A.8 FSC.A.9
           <dbl>   <dbl>   <dbl>   <dbl>   <dbl>   <dbl>   <dbl>   <dbl>   <dbl>
       1   3672.   7933   15120   10231.   2373.   987.    763.    506.   291.  
       2   2467.    600.   1038.   1732.    626.    99.9    52      34     21   
       3   2002.    350.   1455.   2214.    426.    51.6    21.8    11      5.88
       4   2243.   4762   14133.  12042    4293.  1678.   1080.    720.   471   
       5   1613.   6126.  12640    9500.   4308.  2369    1710.   1269.   930.  
       6   7123.   2084.   2416.   1390     385.   113.     64.5    43.5   28.5 
       7   2170.   1259    2244.   8144    8961.  2995.   1021.    688.   444.  
       8   4217.   4618.   4175.   2984.   1216.   563.    393.    260.   167.  
       9   2081    2071.   2212    1933    2202.  1672.    679.    223.   110.  
      10   2772.   8263.  13603.  10422.   3825   1414.    768.    508.   314.  
      # ... with 100 more rows, and 231 more variables: FSC.A.10 <dbl>,
      #   SSC.A.1 <dbl>, SSC.A.2 <dbl>, SSC.A.3 <dbl>, SSC.A.4 <dbl>, SSC.A.5 <dbl>,
      #   SSC.A.6 <dbl>, SSC.A.7 <dbl>, SSC.A.8 <dbl>, SSC.A.9 <dbl>, SSC.A.10 <dbl>,
      #   Lambda.1 <dbl>, Lambda.2 <dbl>, Lambda.3 <dbl>, Lambda.4 <dbl>,
      #   Lambda.5 <dbl>, Lambda.6 <dbl>, Lambda.7 <dbl>, Lambda.8 <dbl>,
      #   Lambda.9 <dbl>, Lambda.10 <dbl>, Kappa.1 <dbl>, Kappa.2 <dbl>,
      #   Kappa.3 <dbl>, Kappa.4 <dbl>, Kappa.5 <dbl>, Kappa.6 <dbl>, ...

