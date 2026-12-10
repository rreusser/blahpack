`zgesv` solves a square complex linear system $AX = B$. It factors $A = PLU$ by Gaussian elimination with partial pivoting, then solves using the factors.

**Example: currents in an AC circuit.** A 10 V source at $\omega = 1000$ rad/s drives two loops. Loop 1 has a resistor $R = 2\ \Omega$ and an inductor $L = 4$ mH. The inductor is shared with loop 2, which also has a capacitor $C = 500\ \mu\text{F}$. With phasors, the inductor's impedance is $j\omega L = 4j\ \Omega$ and the capacitor's is $1/(j\omega C) = -2j\ \Omega$, where $j = \sqrt{-1}$ as engineers write it. Kirchhoff's voltage law around each loop gives the mesh currents $I_1$ and $I_2$:

$$
\begin{bmatrix} 2 + 4j & -4j \\ -4j & 4j - 2j \end{bmatrix}
\begin{bmatrix} I_1 \\ I_2 \end{bmatrix}
=
\begin{bmatrix} 10 \\ 0 \end{bmatrix}
$$

The code below uses [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) to build the inputs from [`@stdlib/array-complex128`](https://www.npmjs.com/package/@stdlib/array-complex128) arrays, and [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array) to read the results. Each complex number takes two slots, real part then imaginary part, row by row.

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import Complex128Array from '@stdlib/array-complex128';
import zgesv from '@rreusser/blahpack/lapack/zgesv/ndarray';

// [ 2+4i, -4i ]
// [  -4i,  2i ]
const A = array( new Complex128Array( [ 2, 4, 0, -4, 0, -4, 0, 2 ] ), { 'shape': [ 2, 2 ] } );

// [ 10 ]
// [  0 ]
const B = array( new Complex128Array( [ 10, 0, 0, 0 ] ), { 'shape': [ 2, 1 ] } );

const { info } = zgesv( A, B );
// info => 0

ndarray2array( B );
// returns [ [ 1+2i ], [ 2+4i ] ]

// The amplitude of the source current, in amperes:
const I1 = B.get( 0, 0 );
Math.hypot( I1.re, I1.im );
// returns ~2.23607
```

The solution overwrites `B`: $I_1 = 1 + 2j$ A and $I_2 = 2 + 4j$ A. The current through the shared inductor is $I_1 - I_2 = -1 - 2j$ A. The magnitude of each phasor is the amplitude of the current, and its angle is the phase. $I_1$ has amplitude $\sqrt{5}$ A and leads the source voltage by $\arctan 2 \approx 63.4°$, because the circuit as a whole looks capacitive: $V / I_1 = 2 - 4j\ \Omega$. `A` is overwritten by its $L$ and $U$ factors, and the returned `IPIV` records the row swaps. A positive `info` means that $U_{ii}$ is exactly zero, so $A$ is singular and `B` holds no solution.

For the real case, see [`dgesv`](../dgesv) and its worked example. To solve again with the same matrix, pass the factors to [`zgetrs`](../zgetrs) rather than factoring again.
