# Reproducing the calculations

## Exact calculations

Python 3.10 or later suffices. Use ordinary Python with assertions enabled. The calculations use the standard library. From this directory run

    python3 -I -B check_mixed.py
    python3 -I -B check_projections.py
    python3 -I -B check_low_twists.py
    python3 -I -B check_sharpness.py
    python3 -I -B check_complements.py
    python3 -I -B check_coefficients.py
    python3 -I -B check_normalization.py

Compare the first four outputs, concatenated in this order, with results.txt. Compare the fifth with complements.txt, the sixth with coefficients.txt and the seventh with normalization-results.txt. The scripts do not import each other. Run them with assertions enabled. An exit status of zero means that the executed assertions passed.

### Mixed checks

The first script represents polynomials as linear combinations of distinct monomials. Each tensor column is multiplied by each monomial in a chosen basis of the determinant power. Elimination modulo the indicated prime gives the dimension of the resulting span over the prime field. The row-order check replaces one coordinate in each full block by the determinant functional, performs elimination in that row order, and compares every prefix dimension to the sum of the charges in the proof of Section 4.

The test families used for the mixed dimensions and flag checks are as follows.

- In the script the label “plane” uses a rank-r matrix with identity columns and one additional column of r independent variables. Its Plücker image is projective r-space. The tested dimension per output is the sum over a from 0 to min(r,u) of binom(u,a) binom(j+r-a,r-a) divided by r^a. This is the Euler formula from the universal quotient sequence with line kernel O(-1). The tests use r = 2 and 3.
- The surface uses columns e1, e2, x e1, y e2 with independent x and y. Averaging the dimensions on words with a given count of e1 gives (1+j+u/2)^2 - u/4.
- The cubic uses e1, e2, t e1, t^3 e1. Section 5 gives the exact correction 2^(-u) at j = 0.
- These tests run in characteristics 2, 3 and 5, including cases in which the characteristic divides r factorial. They cover 240 mixed dimensions and 1,110 prefix ranks.

The additional 510 curve tests use the columns e1, e2, (t^a,t^b), with coprime 1 <= a < b <= 7, in characteristics 2 and 3. The image is a plane curve of degree b and arithmetic genus (b-1)(b-2)/2. The Euler polynomial is b(j+u/2) + 1 - (b-1)(b-2)/2. The script tests this value at the specific twists listed in the code, including large twists compared to the tensor length. No universal threshold is inferred from those tests.

### Projection checks

The second script tests word packings, the earlier coefficient flag inequality, and specializations of three function-field systems. In the last test it enumerates all 78,900 nonzero row spaces in four dimensions over the field with 16 elements for each of the three systems. It also evaluates explicit binary projections on the symbolic columns. Specialization can decrease the minimum. When the upper and lower bounds differ by one, every specialized minimizer is retested on its constant input kernel over the original function field. This rules out the smaller value in all four disputed cases.

### Why the specialization certificates work

Let $A$ be the polynomial tensor matrix for a test, with $N$ input columns, $M$ output rows and rational function field $K$ over $k$. A constant input subspace $U\subset k^N$ can be killed by a rank-$i$ quotient exactly when
$$
\operatorname{rank}_K(A|_U)\le M-i.
$$
Necessity follows from the dimension of the kernel. For sufficiency extend the image span to an $(M-i)$-plane. Hence $w_i$ equals $N$ minus the maximum dimension of such a $U$. Equivalently, this is the fixed-rank step in the argument for (5.7).

Choose a $k$-basis of $U$. Its image matrix has polynomial entries. The minors of size $M-i+1$ that vanish identically still vanish under any specialization of the variables to a field extension of $k$. Thus every feasible $U$ remains feasible, so the specialized minimum $a$ is a lower bound. This argument specializes the tensor matrix alone. It works even when the coefficients of a minimizing quotient have poles.

A binary row space applied to the symbolic columns gives an upper bound $b$ by exact coefficient elimination. If $a=b$ the answer follows. In the remaining cases $b=a+1$. If the generic minimum were $a$, a maximizing generic $U$ of dimension $N-a$ would be killed by some specialized minimizer. Its entire constant input kernel has that same dimension, hence equals $U$. Conversely, any such kernel whose symbolic image has rank at most $M-i$ certifies the value $a$. The script enumerates all specialized minimizing row spaces, transports a binary basis of each kernel to the original columns, and computes that symbolic rank. In the four disputed cases all ranks exceed $M-i$, so the answer is $b$.

For the plane, the initial coefficient packing sends $x^a y^b$ to position $a+3b$ for total degree at most two. The separate division-free rank computation uses $a+32b$. Each elimination step at most doubles the degree bound, and at most three pivot eliminations precede a new pivot in four columns. Thus degree at most 16 in each variable suffices before the final zero test. The wider encoding prevents collisions.

### Low-twist checks

The third script works directly with sparse polynomial coefficients and exact linear algebra over the indicated prime field. The determinant factor is expanded first, and tensoring an echelon basis with the original list advances the length by one. For Weierstrass equations it reduces y² by the monic equation, so that all monomials have y-degree zero or one. It never evaluates x or t at a field element.

There are 636 checks for twists 0 through 3 in characteristics 2, 3, 5 and 32003. Lengths start at zero. For rank two the maximum is 8 in characteristic two and 6 otherwise. For rank three the maxima are 5 and 4. The four conic prefix checks use the determinant row followed by coordinate 11. At length two their combined image has dimension 5 in characteristic two and 6 in each odd characteristic tested.

Rank two uses the identity and one column (x,y). Rank three uses the identity and (1,t,t²). Subtracting the first column and permuting the coordinates gives the form of Corollary 5.3.

- conic uses (t,t²) and cusp uses (t²,t³).
- ref-param uses (t²−1,t³−t). In odd characteristic the two branches at the node come from t=±1. In characteristic two this parametrizes a cusp after replacing t by t+1 and changing y by x.
- ref-weierstrass uses y²=x³+x+1. Its discriminant is −16·31. It is smooth for the three odd primes tested and singular at (1,1) in characteristic two.
- node-char2 uses x=t²+t and y=tx. Its equation y²+xy=x³ has distinct tangent lines y=0 and y=x at the node.
- elliptic-char2 uses y²+y=x³. The affine partial derivative in y is 1, and the derivative in the homogenizing variable is nonzero at infinity.

The conic comparisons test proved identities. The cubic values in this third script test finite observations only. For the raw dimension minus 2^u times the Euler polynomial they compare against 1 at (u,j)=(0,0), (−u³+2u²−5u+4)/2 for positive u at j=0, −u(u+1)/2 at j=1 and 0 at j=2,3. These curves have one mixed extra column, unlike the split cubic in Section 5.3. No extrapolation of these cubic checks is used in the proofs.

### Sharpness

The fourth script computes 2,550 coordinate costs directly from the monomial exponents for the split system of Section 5.1 in dimensions 1 through 5. It also checks the leading and next coefficients by exact rational interpolation for dimensions 1 through 12 and evaluates the interpolants on separate inputs.

### Complement, flag and sharpness checks

The fifth script uses binary elimination with two bits for coefficients in the basis $1,\omega$ of $\mathbb F_4$, where $\omega^2=\omega+1$. It enumerates the actual input words for three systems $[I_2\mid C]$ over $k=\mathbb F_2$.

- **plane** uses $C=(x,y)^{\mathrm t}$ in $k(x,y)$. The closure is the quotient plane with its nonsplit universal quotient. Indeed the kernel is $\mathcal O(-1)$, so the two Chern classes of the quotient are $H,H^2$. A sum of lines would require integer degrees with sum and product both one.
- **constants** uses $C=(\omega t,t^2)^{\mathrm t}$ in $\mathbb F_4(t)$. The quotient field contains $\omega^2=(\omega t)^2/t^2$ and hence also $t$. The extension over $k$ is nonregular because of the larger constant field. The code retains polynomial coefficients in $t$.
- **finite** uses $C=(\omega,\omega^2)^{\mathrm t}$ in $\mathbb F_4$. Subtracting the second identity column leaves $\omega(1,1)^{\mathrm t}$. In a constant basis containing $(1,1)^{\mathrm t}$ the tensor image has one scalar coordinate over $k$ and all others over $\mathbb F_4$. Thus $w_i=2i-1$. Every quotient loses at most one binary dimension from the full two-dimensional scalar spaces, and a coordinate quotient retaining the exceptional direction attains the bound.

For $1\le n\le6$ the script forms determinant rows and all other rows in the specified order. It computes successive binary row ranks directly, and independently computes the mixed costs for maximal complete prefixes using the original columns. It checks both lower bounds against the flag and the flag against the sum of those costs. These are finite inequalities between computed dimensions. Only the finite example has a separate search here for exact minima. At lengths 2 and 3 the script enumerates every normalized row and every kernel line over $\mathbb F_4$, testing the two extreme proper quotient ranks. For a line with pivot $v_p=1$ the quotient sends $x$ to the list $x_j+v_jx_p$ for $j\ne p$.

The remaining checks compare explicit word multiplicities with the biased binomial law for $2\le r\le5$, $1\le d\le3$, $1\le n\le6$. They test reflection at every complementary size through $n=14$. For the balanced family they enumerate exponent sums, check products of determinant monomials at twists one and two, and compare normalized costs for $1\le r,d\le4$ and $1\le n\le5$. Optimality there uses the direct-sum proof in Section 5.1.

### Multilinear coefficients

The sixth program checks equation (B.2) by enumerating labels for $0\le u\le 7$ and nine partitions, including the empty partition. In rank zero the Grassmannian is a point and the sheaf is its structure sheaf. For $1\le s\le 3$, consider the line in $\operatorname{Gr}_s(\mathbb C^{s+1})$ obtained by fixing $s-1$ trivial quotient directions and varying a one-dimensional quotient of $\mathbb C^2$. Its tautological quotient restricts to $\mathcal O(1)\oplus \mathcal O^{s-1}$. Take the pushforward of $\mathcal O(b)$ from this line for $b=-4,-1,0,3$.

In the enumeration, each label occurs just once. It can appear in a box of the Schur tableau, in the $\mathcal O(1)$ summand, or in one of the trivial directions. The program explicitly counts increasing fillings on each chosen label set. If $a$ labels use $\mathcal O(1)$, the remaining sheaf contribution has Euler characteristic $b+a+1$. Negative answers are expected because the class is a derived pushforward.

Independently, the formula uses the hook length formula for the Specht dimension and chooses $v$ labels out of $u$, with $v$ the size of the partition. For $u\ge v$ and $s>0$, set $t=u-v$. The Euler factor for the remaining labels is
$$
(b+1)s^t+t s^{t-1}.
$$
Indeed the tensor power has rank $s^t$ and degree $t s^{t-1}$ on the line. The degree is zero at $t=0$. If $s=0$ only $u=v$ can contribute. The program also checks $u<v$. In all, 936 signed values are compared, of which 113 are negative.

### Normalization of the cuspidal cubic

The seventh program checks Section 5.4 of the revised main paper. For the tensor system with columns $e_1,e_2,te_1,t^3e_1$, it compares the minima of the projected section dimensions on the cubic and its normalization. The predicted difference is $i-1$ at rank $i$. The two minima allow separate choices of quotient. A fixed quotient can give a different difference even at rank one.

The program enumerates monomial exponents and compares sorted sums for all 16,382 ranks across tensor lengths 1 through 13. It also computes the images of 9,170 quotient matrices by exact elimination over rational function fields in characteristics 2, 3 and 5 at lengths 1 and 2. The free entries in reduced row echelon form range over the prime field together with $t$, $1/t$ and $1/(t-1)$. This is a finite sample of the possible rational functions. See the [recorded results](normalization-results.txt).

Finite tests do not establish the general normalization formula, the tail estimates, the asymptotic cutoffs, the geometric lifting argument or the functor-category comparison.
