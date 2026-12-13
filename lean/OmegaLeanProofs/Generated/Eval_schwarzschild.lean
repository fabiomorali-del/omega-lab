import Mathlib

namespace OmegaEval

def cand (r : Float) : Float := (Float.pow ((1.0 : Float) + ((-2.0 : Float) * (1.0 / r))) (0.5 : Float))

#eval cand (2.5 : Float) / (0.44721359549995787 : Float)
#eval cand (5.0 : Float) / (0.7745966692414834 : Float)
#eval cand (7.5 : Float) / (0.8563488385776753 : Float)
#eval cand (10.0 : Float) / (0.8944271909999159 : Float)
#eval cand (12.5 : Float) / (0.916515138991168 : Float)
#eval cand (15.0 : Float) / (0.9309493362512627 : Float)
#eval cand (17.5 : Float) / (0.9411239481143202 : Float)
#eval cand (20.0 : Float) / (0.9486832980505138 : Float)

end OmegaEval
