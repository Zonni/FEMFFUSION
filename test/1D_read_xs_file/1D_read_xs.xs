# Cross sections of the perturbed materials against time, read by
# Type_Perturbation = Read_XS_File. Two energy groups, nine values per
# material and time, in the order
#   sigma_tr1 sigma_a1 nu_sigma_f1 sigma_f1 sigma_12 sigma_tr2 sigma_a2 nu_sigma_f2 sigma_f2
# The solver interpolates linearly in time between consecutive Time entries.
#
# Material 2 loses 2% of its thermal absorption over the first half second and
# then holds, which inserts positive reactivity and raises the power.

N_Perturbed_Materials 1
Perturbed_Materials   2
N_Time_Steps          3

XSECS
Time 0.0
  2   4.67810e-01 1.17659e-02 5.62285e-03 5.62285e-03 1.60795e-02   1.09620e-01 1.07186e-01 1.45865e-01 1.45865e-01
Time 0.5
  2   4.67810e-01 1.17659e-02 5.62285e-03 5.62285e-03 1.60795e-02   1.09620e-01 1.05042e-01 1.45865e-01 1.45865e-01
Time 1.0
  2   4.67810e-01 1.17659e-02 5.62285e-03 5.62285e-03 1.60795e-02   1.09620e-01 1.05042e-01 1.45865e-01 1.45865e-01
