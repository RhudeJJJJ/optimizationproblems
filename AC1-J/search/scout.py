from dr import *
Q=1.5026402445830542
def score(d):
 return I(F(d)*(H+F(d)/(2*R)))[:len(g)]*4/R-2*Q*d.mean()-Q*d.mean()**2
