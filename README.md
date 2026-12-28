# TPCSM
**Tibetan Plateau Climate System Model**

## TPCSM-original
TPCSM was initially developed from the Weather Research and Forecasting (WRF) model version 4.0, by the research group led by Kun Yang @THU. For more details about the development, please refer to Yang et al. 2025

Ref.

Yang, K., Zhou, X., Ma, X., Chen, D., Chen, F., Dai, Y., Jiang, Y., Huang, A., Lin, Y., Liu, J., Lu, H., Sun, J., Wang, J., Wang, Y., Yue, S., Zhao, D. and Li, X. (2025) **A physically-refined regional climate model for the Tibetan Plateau**, *Science Bulletin*, 70(23), 4070–4079. DOI:[10.1016/j.scib.2025.10.035](https://doi.org/10.1016/j.scib.2025.10.035).

## TPCSM-V2
The changes made on WRF version 4.0 for TPCSM-original were cloned to WRF version 4.7.1. Additionally, an optimized scheme for frozen soil permeability by Kai Yang @LanzhouU (Yang et al. 2023) was added.

Ref.
 
Yang, K., Yang, J., Zhaoye, P., Zhang, F., Zhang, G. and Wang, C. (2023) **Optimization and Validation of Soil Frozen‐Thawing Parameterizations in Noah‐MP**, *Journal of Geophysical Research: Atmospheres*, 128(23). DOI:[10.1029/2022jd038217](https://doi.org/10.1029/2022JD038217).

## This version
 - All the features brought by TPCSM-origina/TPCSM-V2 were cloned to WRF version 4.8.x.
 - Following noahmp 5.x, codes corresponing to LSM updates for TPCSM are refractored.
 - TOFD scheme is also refractored: `phys/physics_mmm/bl_tofd.F90` for general application; `phys/module_bl_tofd.F` for being called by PBL driver. 


## Usage
### TOFD (Turbulent Orographic Form Drag)

```
&dynamics
    tofd_opt = 1,
```

TOFD was introduced for improvement of simulating winds (especially for but not limited to near-surface winds) and associated processes. It requires the following corresponding static geographical data (when running WPS):

```
geogrid/GEOGRID.TBL.ARW:name = SDFOR_GDS4_SFC
```

Ref.

Zhou, X., Yang, K. & Wang, Y. (2018) **Implementation of a turbulent orographic form drag scheme in WRF and its application to the Tibetan Plateau**, *Clim Dyn,* 50, 2443–2455. DOI:[10.1007/s00382-017-3677-y](https://doi.org/10.1007/s00382-017-3677-y). 

Wang, Y., Yang, K., Zhou, X. et al. (2020) **Synergy of orographic drag parameterization and high resolution greatly reduces biases of WRF-simulated precipitation in central Himalaya**, *Clim Dyn,* 54, 1729–1740. DOI:[10.1007/s00382-019-05080-w](https://doi.org/10.1007/s00382-019-05080-w).

### Gauss-PDF for Cloud Macrophysics

```
&physics
    shcu_physics = 2,      !CAMUWSHCUSCHEME
    bl_pbl_physics = 9,    !CAMUWPBLSCHEME
    sf_sfclay_physics = 1, !SFCLAYREVSCHEME
    icloud = 4,            !Gauss-PDF 
```

The GPDF scheme for cloud macrophysics assumpts that q and θ~v~ is Gauss distributed within a grid cell. The scheme improves cloud macrophysiscs and associated radiation effect and its feedback.

Ref.

Qin, Y. and Lin, Y. (2018) **Alleviated Double ITCZ Problem in the NCAR CESM1: A New Cloud Scheme and the Working Mechanisms**, *Journal of Advances in Modeling Earth Systems*, 10(9), pp. 2318–2332. DOI:[10.1029/2018ms001343](https://doi.org/10.1029/2018ms001343).

Liu, J., Yang, K., Zhao, D., Wu, P., Wang, J., Zhou, X., Lin, Y., Lu, H., Jiang, Y. and Shi, J. (2024) **Cloud Radiative Feedback to the Large‐Scale Atmospheric Circulation Greatly Reduces Monsoon‐Season Wet Bias Over the Tibetan Plateau in Climate Modeling**, *Geophysical Research Letters*, 51(14). DOI:[10.1029/2024gl109180](https://doi.org/10.1029/2024gl109180).

### RAD\_3DT for 3D Terrain Effect on Radiation Transfer

```
&physics
    rad_3dt_opt = 1 (maxdom),
```

It reuires the following corresponding static geographical data (when running WPS):

```
geogrid/GEOGRID.TBL.ARW:name = U_CAI 
geogrid/GEOGRID.TBL.ARW:name = V_CAI 
geogrid/GEOGRID.TBL.ARW:name = W_CAI 
geogrid/GEOGRID.TBL.ARW:name = DIF_CAI 
geogrid/GEOGRID.TBL.ARW:name = REF_CAI 
```

This is a parameterization scheme introduced for accounting for 3D sub-grid terrain solar radiative effect based on the mountain radiation theory.

Ref.

Huang, A., Gu, C., Zhang, Y., Li, W., Zhang, L., Wu, Y., et al. (2022). **Development of a clear-sky 3D sub-grid terrain solar radiative effect parameterization scheme based on the mountain radiation theory**, *Journal of Geophysical Research: Atmospheres*, 127, e2022JD036449. DOI:[10.1029/2022JD036449
](https://doi.org/10.1029/2022JD036449).

### Lake

Optimized parameters based on observations at Nam Co were introduced. No speciall setup needed.

### Soil Organic Matter

```
&physics
    sf_surface_physics = 4, !NoahMP

&noah_mp
    opt_soil = 5, 
    opt_pedo = 1,
```

It reuires the following corresponding static geographical data (when running WPS):

```
geogrid/GEOGRID.TBL.ARW:name = SOILCOMPDAI
```

Ref.

Sun, J., Y. Chen, K. Yang, H. Lu, L. Zhao, and D. Zheng, (2021) **Influence of Organic Matter on Soil Hydrothermal Processes in the Tibetan Plateau: Observation and Parameterization**, *J. Hydrometeor.*, 22, 2659–2674. DOI:[10.1175/JHM-D-21-0059.1](https://doi.org/10.1175/JHM-D-21-0059.1).

Sun, J., K. Yang, H. Lu, X. Zhou, X. Li, Y. Chen, W. Guo, and J. S. Wright, (2023) **Land–Atmosphere Feedbacks Weaken the Cooling Effect of Soil Organic Matter Property toward Deep Soil on the Eastern Tibetan Plateau**, *J. Hydrometeor.*, 24, 105–117. DOI:[10.1175/JHM-D-22-0074.1](https://doi.org/10.1175/JHM-D-22-0074.1).

### Bedrock

```                                                                             
&physics                                                                        
    sf_surface_physics = 4, !NoahMP
```

It reuires the following corresponding static geographical data (when running WPS):

```
geogrid/GEOGRID.TBL.ARW:name = SOILCTOP
geogrid/GEOGRID.TBL.ARW:        interp_option = bedrock:nearest_neighbor                               #>>>CL: +bedrock
geogrid/GEOGRID.TBL.ARW:        rel_path= bedrock:soil_TPbedrock_data/                                 #>>>CL: +bedrock
```

Keep in mind also to have the following specification in namelist.wps:

```
&geogrid
    geog_data_res = 'default+bedrocki',
```

Ref.

Yue, S., Yang, K., Lu, H., Zhou, X., Chen, D., & Guo, W. (2021) **Representation of stony surface-atmosphere interactions in WRF reduces cold and wet biases for the Southern Tibetan Plateau**, *Journal of Geophysical Research: Atmospheres*, 126, e2021JD035291. DOI:[10.1029/2021JD035291](https://doi.org/10.1029/2021JD035291).

### Bare Ground Thermal Roughness 

```                                                                             
&physics                                                                        
    sf_surface_physics = 4, !NoahMP

&noah_mp
    opt_sfc = 3,
```

Ref.

Yang, K., Koike, T., Fujii, H., Tamagawa, K., and Hirose, N. (2010) **Improvement of surface flux parametrizations with a turbulence-related length**, *Quarterly Journal of the Royal Meteorological Society*, 128(584), 2073-2087.

Zhou, X., Yang, K., Jiang, Y., Sun, J., Chen, Y., Li, X., et al. (2022) **The influence of bare ground thermal roughness length parameterization on the simulation of near-surface air and skin temperatures over the Tibetan Plateau**, *Journal of Geophysical Research: Atmospheres*, 127, e2022JD037245. DOI:[10.1029/2022JD037245](https://doi.org/10.1029/2022JD037245).

### Sss (Shallow Snow-Soil) Albedo Scheme

```                                                                             
&physics                                                                        
    sf_surface_physics = 4, !NoahMP

&noah_mp
    opt_alb = 4, ! (different from TPCSM-V2/-original, where 3 is assigned to activate this option)
```

Ref.

Wang, W.,  Yang, K.,  Zhao, L.,  Zheng, Z., and Moore, J. C. (2020) **Characterizing surface albedo of shallow fresh snow and its importance for snow ablation on the interior of the Tibetan Plateau**, *Journal of Hydrometeorology*, 21.

### Terrain-effect on Snow Coverage

```                                                                             
&physics                                                                        
    sf_surface_physics = 4, !NoahMP

&noah_mp
    fsno_ter = .true.,
```

Ref.

Zhou, X., Ding, B., Yang, K., Pan, J., Ma, X., Zhao, L., et al. (2023) **Reducing the cold bias of the WRF model over the Tibetan Plateau by implementing a snow coverage-topography relationship and a fresh snow albedo scheme**, *Journal of Advances in Modeling Earth Systems*, 15, e2023MS003626. DOI:[10.1029/2023MS003626](https://doi.org/10.1029/2023MS003626).

### Optimized LAI

```                                                                             
&physics                                                                        
    sf_surface_physics = 4, !NoahMP

&noah_mp
    dveg = 8,
```

### IMPED option for frozen soil permeability

```                                                                             
&physics                                                                        
    sf_surface_physics = 4, !NoahMP

&noah_mp
    opt_inf = 3,
```

Ref.

Yang, K., Yang, J., Zhaoye, P., Zhang, F., Zhang, G. and Wang, C. (2023) **Optimization and Validation of Soil Frozen‐Thawing Parameterizations in Noah‐MP**, *Journal of Geophysical Research: Atmospheres*, 128(23). DOI:[10.1029/2022jd038217](https://doi.org/10.1029/2022JD038217).    

### VirtualFreezePoint instead of ConstFreezePoint

```                                                                             
&physics                                                                        
    sf_surface_physics = 4, !NoahMP

&noah_mp
    use_tvfrz = .true.,
```

Ref.

Yang, K., Yang, J., Zhaoye, P., Zhang, F., Zhang, G. and Wang, C. (2023) **Optimization and Validation of Soil Frozen‐Thawing Parameterizations in Noah‐MP**, *Journal of Geophysical Research: Atmospheres*, 128(23). DOI:[10.1029/2022jd038217](https://doi.org/10.1029/2022JD038217).    

### WPS
For convenience, you may

```
$ln -sf WPS/geogrid/GEOGRID.TBL.ARW.TPCSM WPS/geogrid/GEOGRID.TBL
```

to have all the static geographical data potentially requied by TPCSM processesd by WPS.
