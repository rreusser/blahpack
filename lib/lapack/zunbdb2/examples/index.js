/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zunbdb2 from './../lib/index.js';

// Build an M=8, P=2, Q=2 complex matrix [X11; X21] with orthonormal columns. Each column has two non-zero entries (1/sqrt(2) each), one in X11 and one in X21.
const sq2 = 1.0 / Math.sqrt( 2.0 );

// X11 is 2x2, column-major: column 0 = [sq2; 0], column 1 = [0; sq2].
const X11 = new Complex128Array( [ sq2, 0.0, 0.0, 0.0, 0.0, 0.0, sq2, 0.0 ] );

// X21 is 6x2, column-major: column 0 has sq2 at row 0, column 1 has sq2 at row 3.
const X21 = new Complex128Array( 6 * 2 );

const THETA = new Float64Array( 2 );
const PHI = new Float64Array( 1 );
const TAUP1 = new Complex128Array( 1 );
const TAUP2 = new Complex128Array( 6 );
const TAUQ1 = new Complex128Array( 2 );

// Workspace large enough for both zlarf scratch (max(P-1, M-P, Q-1) = 6) and zunbdb5 scratch (Q-1 = 1).
const WORK = new Complex128Array( 16 );

X21.set( [ sq2, 0.0 ], 0 );
X21.set( [ sq2, 0.0 ], 6 + 3 );

zunbdb2( 'column-major', 8, 2, 2, X11, 2, X21, 6, THETA, 1, PHI, 1, TAUP1, 1, TAUP2, 1, TAUQ1, 1, WORK );

console.log( 'THETA =', Array.prototype.slice.call( THETA ) ); // eslint-disable-line no-console
console.log( 'PHI   =', Array.prototype.slice.call( PHI ) ); // eslint-disable-line no-console
