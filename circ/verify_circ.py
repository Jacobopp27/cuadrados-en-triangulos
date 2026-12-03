"""verify_circ.py — comprobación EXACTA de un empaque de círculos iguales.

Lee el archivo de circ.c (cabecera '# tipo=.. param=.. n=.. r=..' y coordenadas x y),
toma un radio R un poco por debajo del calculado (truncado a 15 cifras) y comprueba con
aritmética exacta que N círculos de radio R con esos centros caben sin solaparse:
  pares:      d^2 >= 4 R^2                          (racional exacto)
  rect A:     R <= x <= 1-R,  R <= y <= A-R          (racional exacto)
  tri:        x, y >= R  y  (1-x-y) >= R*sqrt(2)     (exacto: 1-x-y >= 0 y (1-x-y)^2 >= 2R^2)
  quad:       x, y >= R  y  x^2+y^2 <= (1-R)^2       (exacto)
  poly K:     distancia a cada lado >= R             (60 cifras, margen 1e-40: los vértices son irracionales)
Uso: python verify_circ.py archivo [récord_r]
"""
import sys, re
from fractions import Fraction as F
from decimal import Decimal, getcontext
getcontext().prec = 80

def main():
    fn = sys.argv[1]; lines = open(fn).read().split('\n')
    h = dict(re.findall(r'(\w+)=(\S+)', lines[0]))
    tipo, param, n = h['tipo'], h['param'], int(h['n'])
    P = [tuple(F(v) for v in l.split()[:2]) for l in lines[1:] if l.strip()]
    assert len(P) == n, f"leí {len(P)} centros, esperaba {n}"
    r = float(h['r'])
    md2 = min((a[0]-b[0])**2 + (a[1]-b[1])**2 for i, a in enumerate(P) for b in P[i+1:])
    def check(R):
        ok_pairs = md2 >= 4 * R * R
        if tipo == 'rect':
            A = F(param); ok_b = all(R <= x <= 1 - R and R <= y <= A - R for x, y in P)
        elif tipo == 'tri':
            ok_b = all(x >= R and y >= R and 1 - x - y >= 0 and (1 - x - y)**2 >= 2 * R * R for x, y in P)
        elif tipo == 'quad':
            ok_b = all(x >= R and y >= R and R <= 1 and x*x + y*y <= (1 - R)**2 for x, y in P)
        elif tipo == 'poly':
            import mpmath; mpmath.mp.dps = 60
            K = int(param); ap = mpmath.cos(mpmath.pi / K); ok_b = True
            Rm = mpmath.mpf(R.numerator) / R.denominator
            for k in range(K):
                th = 2 * mpmath.pi * (k + mpmath.mpf(1) / 2) / K + mpmath.pi / 2
                c, s_ = mpmath.cos(th), mpmath.sin(th)
                for x, y in P:
                    d = ap - (mpmath.mpf(x.numerator) / x.denominator * c + mpmath.mpf(y.numerator) / y.denominator * s_)
                    if d < Rm + mpmath.mpf('1e-40'): ok_b = False
        else:
            sys.exit("tipo desconocido")
        return ok_pairs, ok_b
    # radio truncado a 15 cifras; si el último dígito no alcanza (redondeo binario del
    # recipiente, p. ej. 0.8 en doble precisión), se baja de a 1e-15 hasta 20 veces
    for k in range(21):
        R = F(int(r * 10**15) - k, 10**15)
        ok_pairs, ok_b = check(R)
        if ok_pairs and ok_b: break
    print(f"{tipo} {param} n={n}: radio comprobado R = {Decimal(R.numerator) / Decimal(R.denominator)}  "
          f"pares {'OK' if ok_pairs else 'FALLA'}, bordes {'OK' if ok_b else 'FALLA'}")
    if len(sys.argv) > 2 and ok_pairs and ok_b:
        rec = Decimal(sys.argv[2]); Rd = Decimal(R.numerator) / Decimal(R.denominator)
        if Rd > rec: print(f"MEJORA: supera el récord {rec} por {Rd - rec:.3E} ({(Rd - rec) / rec * 100:.5f} %)")
        else: print(f"No mejora: récord {rec}, diferencia {Rd - rec:.3E}")
    if not (ok_pairs and ok_b): sys.exit(1)

if __name__ == "__main__":
    main()
