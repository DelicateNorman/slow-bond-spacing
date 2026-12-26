# Checks and limitations

## Analytical argument

- Read [1], Section 4.2 and Eq. (44). The strict count condition excludes the antipodes at half filling. Their coefficient applies to every other separation in the shorter half. For n=d=2 the exact current is 2r/(3+3r), so the quadratic loss coefficient is 2/3. Extending their formula to that boundary would instead give 5/9.
- Verified both the normalization of failed slow attempts and the endpoint term in the sorted states. With one intervening site the only successor term of positive weight is immediately available and the second coefficient vanishes.
- The distance D counts half the mismatch with the sorted state at the same segment count. It changes under a slow jump by at most two even when the sorted target moves. The fast clocks give a common nonexpanding map on pairs of strings. The sorting tail is bounded from the order with all particles first, uniformly over both segments. At n=2 its displayed upper bound is below 1/4.
- The waiting-time recurrence counts the m-th jump at each bond. The rate parameter enters linearly after dividing all rates by the slow rate. Convexity applies to the reciprocal of the scaled flow at fixed placement. It does not compare the different placements directly.
- A separate analytical review checked Sections 1–11. In an additional test, exact summation of products of Erlang survival probabilities checked the fast equation and bounds in 134140 labeled state and spacing pairs through 16 sites. This larger range checks local identities only.

## Finite comparisons

- The involution preserves the sum of slow jump indicators. Self-transitions of the orbit process must enter this sum. For the stationary law its ordinary generator ignores them. The unreduced determinants can vanish at zero. In this data set they vanish to order floor(d/2) after reflection and particle-hole reduction.
- A preliminary checker incorrectly assigned the unreduced state count exponent d to the reduced determinants, and doubled the homogeneous test. Both were corrected before all reported comparisons. With an independent full stationary solve the tested observable is the current across one slow bond.
- The modular reconstruction bound dominates the sum of the shifted nonnegative coefficients of each determinant. Primes are tested for primality and invertibility of each base matrix is checked. Strictly positive transformed coefficients give inequalities throughout the open interval, including rates arbitrarily close to one.
- The full labeled check compares 7156 exact fast recursions and 60 modular stationary solutions. A separate sparse linear solve at r=7/17 matches all 20 reported currents to an absolute difference below 1.2e−16. The controls reject 27 malformed or altered inputs, including changes to individual coefficients.

No proof of coefficient positivity is offered beyond 12 sites. A failed coefficient test by itself would not be a counterexample. There is no uniform-in-size inference from the numerical current checks.
