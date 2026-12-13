import Mathlib
def f (r : Float) : Float := Float.sqrt (1.0 + (-2.0) * (1.0 / r))
#eval f 2.5
#eval (f 2.5).toString
#eval repr (f 2.5)
#eval f 2.5 * 1000000000000.0
