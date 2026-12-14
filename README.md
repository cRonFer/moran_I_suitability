# moran_I_suitability

This is the code to calculate Moran's I metrics of a suitability species models. 
There are 1288 species occupying arid habitats. 
Moran's I is calculated for each aridity threshold and both zones as follows:

Moran_bottom: Moran's I suitability values in the bottom buffer (threshold -0.1 AI)
Moran_top: Moran's I suitability values in the top buffer (threshold +0.1 AI)


### Aridity threshold 0.1	zone = CODE
0.53 – 0.54	= 1 \n
0.54 - 0.55	= 2\n
0.68 – 0.69	= 3\n
0.69 – 0.70	= 4\n
0.82 – 0.83	= 5\n
0.83 – 0.84	= 6\n

### Aridity threshold 0.2	zone = CODE
0.52 – 0.54	= 1 \n
0.54 - 0.56	= 2\n
0.67 – 0.69	= 3\n
0.69 – 0.71	= 4\n
0.81 – 0.83	= 5\n
0.83 – 0.85	= 6\n


## RESULTS
Metrics -> moran's I (moran_i_), expectation (expectation_), variance (variance_), standard deviation (sd_dev_) and p-value (p_value_)\N
for each 'model' (see first column) and aridity threshold by zone.

* text file (.csv using sep = ';' and dec = '.') -> 61 columns and 1289 rows. \n
* RDS object (same information as in the text file)\n
* RDS object with 1288 listed objects (each model). \n
