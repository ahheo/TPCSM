# TPCSM-WPS4.6.0
WPS for **Tibetan Plateau Climate System Model (TPCSM)**

## TPCSM-WRF4.7.1-frz: the main repo
See <https://github.com/ahheo/TPCSM-WRF4.7.1-frz>.

## Changes made to original WPS
```
$grep -n "#>>>CL" geogrid/*

geogrid/GEOGRID.TBL:431:name = SDFOR_GDS4_SFC                                                           #>>>CL: for tofd
geogrid/GEOGRID.TBL.ARW:431:name = SDFOR_GDS4_SFC                                                           #>>>CL: for tofd
geogrid/GEOGRID.TBL.ARW.noahmp:106:        interp_option = bedrock:nearest_neighbor                               #>>>CL: +bedrock
geogrid/GEOGRID.TBL.ARW.noahmp:114:        rel_path= bedrock:soil_TPbedrock_data/                                 #>>>CL: +bedrock
geogrid/GEOGRID.TBL.ARW.noahmp:413:name = SDFOR_GDS4_SFC                                                          #>>>CL: n: for tofd
geogrid/GEOGRID.TBL.ARW.noahmp:1103:        interp_option=soilgrids:average_gcell(4.0)+average_4pt+average_16pt+search #>>>CL: old version
geogrid/GEOGRID.TBL.ARW.noahmp:1109:name=SOILCOMPDAI                                                               #>>>CL: n: for orgm
geogrid/GEOGRID.TBL.ARW.noahmp:1153:name = U_CAI                                                                   #>>>CL: n: for rad_3dt
geogrid/GEOGRID.TBL.ARW.noahmp:1159:name = V_CAI                                                                   #>>>CL: n: for rad_3dt
geogrid/GEOGRID.TBL.ARW.noahmp:1165:name = W_CAI                                                                   #>>>CL: n: for rad_3dt
geogrid/GEOGRID.TBL.ARW.noahmp:1171:name = DIF_CAI                                                                 #>>>CL: n: for rad_3dt
geogrid/GEOGRID.TBL.ARW.noahmp:1177:name = REF_CAI                                                                 #>>>CL: n: for rad_3dt
```

Note: corresponding static geographical data required

## WPS4.6.0
See [README-WPS4.6.0](README-WPS4.6.0).
