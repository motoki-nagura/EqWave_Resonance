#!/bin/bash
#   Generate equatorial sections of u, v, dudx, dudy, and dudz

#------------------------------------------------------
grid_name="box_bounded"

exp_name="180dy+90dy"
#exp_name="180dy"
#exp_name="BottomDamp/180dy"

#model_name=""
model_name="ofes2"

#years=`seq 2018 2029`
years=`seq 2020 2020`

dir0="/A/data10/nagura/work/data/ofes_exp/results"

#------------------------------------------------------
lons=0       #   Longitudinal range (full)
lone=70

lats_1=-0.11 #   Latitudinal range (0.1S ~ 0.1N)
late_1=0.11

lats_2=-0.01 #   Latitudinal range (on the equator)
late_2=0.01

#------------------------------------------------------
for year_name in $years; do

  exp_name_1="${exp_name//\//_}"       #  Replace "/" with "_"
  ext_out="_${grid_name}_${exp_name_1}_${year_name}.nc"

  if [[ -n "$model_name" ]]; then
    ext_out="_${model_name}"$ext_out
  fi

  dir1="${dir0}/${model_name}/${grid_name}/${exp_name}/${year_name}/"
  in_u=${dir1}u.nc
  in_v=${dir1}v.nc

  #--------------------

  cdo sellonlatbox,${lons},${lone},${lats_1},${late_1} $in_u ./u_0p1S-0p1N${ext_out}

  cdo sellonlatbox,${lons},${lone},${lats_2},${late_2} $in_u ./u_eq${ext_out}
  cdo sellonlatbox,${lons},${lone},${lats_2},${late_2} $in_v ./v_eq${ext_out}

  python calc_u_gradient.py ${ext_out}

done

exit
