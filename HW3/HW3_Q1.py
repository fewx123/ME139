import sympy as sp

#Angle parameters
z1, z2, z3, z4, z5 = sp.symbols('z1 z2 z3 z4 z5', real=True)

# Link parameters
D2, D3, D4, D5, D6 = sp.symbols('D2 D3 D4 D5 D6', real=True)


def RotZ(angle: sp.Symbol) -> sp.Matrix:
    c = sp.cos(angle)
    s = sp.sin(angle)
    return sp.Matrix([
        [c, -s, 0, 0],
        [s,  c, 0, 0],
        [0,  0, 1, 0],
        [0,  0, 0, 1],
    ])

def RotY(angle: sp.Symbol) -> sp.Matrix:
    c = sp.cos(angle)
    s = sp.sin(angle)
    return sp.Matrix([
        [ c, 0,  s, 0],
        [ 0, 1,  0, 0],
        [-s, 0,  c, 0],
        [ 0, 0,  0, 1],
    ])


def TransX(distance: sp.Symbol | int | float) -> sp.Matrix:
    return sp.Matrix([
        [1, 0, 0, distance],
        [0, 1, 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 1],
    ])

def TransZ(distance): 
    return sp.Matrix([[1,0,0,0],[0,1,0,0],[0,0,1,distance],[0,0,0,1]])

# Q1:
T0A = (
    RotZ(z1)
    @ RotY(z2)
    @ TransX(D2)
    @ RotY(z3)
    @ TransX(D3)
    @ RotY(z4)
    @ TransX(D4)
    @ RotY(z5)
    @ TransX(D5)
)

# Q2:
T0B = T0A @ TransZ(D6)

def main() -> None:
    T0A_simplified = sp.simplify(sp.trigsimp(sp.expand_trig(T0A), method='fu'))
    T0B_simplified = sp.simplify(sp.trigsimp(sp.expand_trig(T0B), method='fu'))

    # Q3: Flatten to sagittal plane
    plane_subs = {z1: 0, z2: 0, D2: 0}
    T1A = sp.simplify(sp.trigsimp(sp.expand_trig(T0A_simplified.subs(plane_subs)), method='fu'))
    T1B = sp.simplify(sp.trigsimp(sp.expand_trig(T0B_simplified.subs(plane_subs)), method='fu'))

    print("T0A (simplified):")
    sp.pprint(T0A_simplified)
    print("\nT0B (simplified):")
    sp.pprint(T0B_simplified)
    print("\nT1A flattened (z1=z2=D2=0):")
    sp.pprint(T1A)
    print("\nT1B flattened (z1=z2=D2=0):")
    sp.pprint(T1B)


if __name__ == "__main__":
    main()


