# Uniform descent from a convex hull of starting profiles

This result concerns ordinary linear convolution with zero extension. Write Bₖ(x,y) for its kth coefficient and F(x) for maxₖ Bₖ(x,x). Every vector below is nonnegative, has length N and the same positive sum S.

**Proposition.** Fix a destination y, choose j with Bⱼ(y,y) = F(y), and let xᵢ be a finite list of starting profiles. Define

    Cᵢₗ = Bⱼ(xᵢ,xₗ) − F(y)
    Eᵢₗ = maxₖ |Bₖ(xᵢ−y,xₗ−y)|
    μ = minᵢ,ₗ (Cᵢₗ − Eᵢₗ).

If μ > 0 then for every x in the convex hull of the starting profiles, z(t) = (1−t)x + ty satisfies

    F(z(t₂)) ≤ F(z(t₁)) − μ(t₂−t₁)       for 0 ≤ t₁ < t₂ ≤ 1.

In particular, y uniquely minimises F on the hull enlarged by y. The criterion requires just one row for C, but E controls all rows. It is sufficient and can fail even on a segment along which every nonzero step improves the starting value.

**Proof.** Write x = Σ λᵢ xᵢ with nonnegative weights summing to one. Let C = Bⱼ(x,x) − F(y), rₖ = Bₖ(x−y,x−y) and E = maxₖ |rₖ|. Bilinearity gives C = Σ λᵢ λₗ Cᵢₗ and E ≤ Σ λᵢ λₗ Eᵢₗ. Hence C−E ≥ μ.

Set fₖ(t) = Bₖ(z(t),z(t)). Its coefficient of t² is rₖ. At any t < 1 and any active row k,

    fₖ(t) ≥ fⱼ(t) = F(y) + (1−t)C − t(1−t)rⱼ.
    fₖ′(t) = (fₖ(1)−fₖ(t))/(1−t) − (1−t)rₖ
           ≤ −C + t rⱼ − (1−t)rₖ ≤ −μ.

The maximum of finitely many quadratics is continuous and piecewise quadratic. After identifying coincident polynomials it has only finitely many switch points. Integrate the derivative on each piece and add the inequalities. Every point of the enlarged hull is some z(t), proving the last assertion.

**Application.** For y = M, j = 350554, take Pan, Plateau3, Zwischenstufe, L, M1 and V. All 21 unordered pairs including diagonals are checked in cone.log. The minimum occurs for V paired with itself. The exact margin is

    μ = 4551965990489640994388910946.

For Q multiply the margin by 2N/S². This gives a uniform decrease for *any* two parameter values on every such segment. It does not impose an optimality condition outside this hull.

**Reproduction.** Run bash monotone.sh on little-endian Linux x86-64. The script starts with the six-profile calculations and then forms the remaining seven products. pack.cpp verifies the radix bound before multiplication. cone.cpp reads the 18-byte coefficients, checks each is below 2¹²⁶ and uses signed 128-bit differences in the order (A−B)+(D−C), so no signed overflow occurs. The integer margin controls the conclusion. The floating-point ratio is diagnostic. endpoint.py independently recomputes all 28 entries at j by direct summation, verifies the masses and compares the 27 entries other than M paired with M to F(M). The proof of the bound for M also requires the full maximum check in verify.py.
