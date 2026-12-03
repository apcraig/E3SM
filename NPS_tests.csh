#!/bin/csh 

set mach = fran
set localstr = fr261202j

set compiler = intel
set casenames = (G10to60 B10to60 G3to18 B6to18 B30)
set compsets = (GMPAS-JRA1p5  WCYCL1950  GMPAS-JRA1p5  WCYCL1950  WCYCL20TR  )
set resolutions = (TL319_ARRM10to60E2r1  arcticx4v1pg2_r025_ARRM10to60E2r1  TL319_ARRMwISC3to18E3r1 ne120pg2_r025_RRSwISC6to18E3r5  ne30pg2_r05_IcoswISC30E3r5)

cd cime/scripts

set numcases = $#casenames

foreach pass (1 2)
@ cnt = 1
while ($cnt <= $numcases)
  set case = $casenames[$cnt].${localstr}

  if (${pass} == 1) then
    ./create_newcase -case ${case} -compset $compsets[$cnt] -res $resolutions[$cnt] -mach ${mach} -compiler ${compiler}
    cd ${case}
    ./case.setup
    if ($casenames[$cnt] == 'B6to18') then
       cat >> user_nl_mpassi <<EOF

config_earth_radius = 6371220.0

EOF
    endif
    cd ../
  endif

  if (${pass} == 2) then
    cd ${case}
    ./case.build
    ./case.submit
    cd ../
  endif

  @ cnt++
end
end

