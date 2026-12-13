import Mathlib

namespace OmegaEval

def cand (beta : Float) : Float := ((2.0 : Float) * (Float.cosh beta))

#eval cand (0.2 : Float) / (2.040133511238152 : Float)
#eval cand (0.7428571428571429 : Float) / (2.5776851431264083 : Float)
#eval cand (1.2857142857142856 : Float) / (3.8937038318595003 : Float)
#eval cand (1.8285714285714285 : Float) / (6.385630358016353 : Float)
#eval cand (2.3714285714285714 : Float) / (10.806032471721045 : Float)
#eval cand (2.914285714285714 : Float) / (18.48988214684029 : Float)
#eval cand (3.4571428571428573 : Float) / (31.75772029884576 : Float)
#eval cand (4.0 : Float) / (54.61646567203297 : Float)

end OmegaEval
