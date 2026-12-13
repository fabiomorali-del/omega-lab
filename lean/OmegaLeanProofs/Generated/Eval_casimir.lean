import Mathlib

namespace OmegaEval

def cand (r : Float) : Float := ((-3.0 : Float) * (1.0 / (r * r * r)))

#eval cand (1.0 : Float) / (-3.0 : Float)
#eval cand (1.5714285714285714 : Float) / (-0.7731029301277236 : Float)
#eval cand (2.142857142857143 : Float) / (-0.3048888888888889 : Float)
#eval cand (2.7142857142857144 : Float) / (-0.15002186907712492 : Float)
#eval cand (3.2857142857142856 : Float) / (-0.08457302539656449 : Float)
#eval cand (3.8571428571428568 : Float) / (-0.052278616064624306 : Float)
#eval cand (4.428571428571429 : Float) / (-0.03454063307710382 : Float)
#eval cand (5.0 : Float) / (-0.024 : Float)

end OmegaEval
