/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zlarrv from './../lib/index.js';

// The representation L*D*L^T - sigma*I of T = [ 1, 0.5; 0.5, 3 ] that dlarre returns (sigma = l[1]), with its eigenvalue approximations relative to sigma:
const d = new Float64Array( [ -2.1180339902640104, -1.598494794863291e-9 ] );
const l = new Float64Array( [ -0.23606797733103202, 3.118033990264011 ] );
const w = new Float64Array( [ -2.2360679790139053, -1.514116002087561e-9 ] );
const WERR = new Float64Array( [ 1.3766092401058425e-15, 9.321479036540918e-25 ] );
const WGAP = new Float64Array( [ 2.236067977499788, 0.38196601125010515 ] );
const ISPLIT = new Int32Array( [ 1 ] );
const IBLOCK = new Int32Array( [ 0, 0 ] );
const INDEXW = new Int32Array( [ 0, 1 ] );
const GERS = new Float64Array( [ 0.5, 1.5, 2.5, 3.5 ] );
const Z = new Complex128Array( 4 );
const ISUPPZ = new Int32Array( 4 );

const info = zlarrv( 'column-major', 2, 0.5, 3.5, d, 1, l, 1, 2.2250738585072014e-308, ISPLIT, 1, 2, 0, 1, 1.0e-3, 1.4901161193847656e-8, 7.450580596923828e-11, w, 1, WERR, 1, WGAP, 1, IBLOCK, 1, INDEXW, 1, GERS, 1, Z, 2, ISUPPZ, 1, null, null ); // eslint-disable-line max-len

console.log( info ); // eslint-disable-line no-console
console.log( new Float64Array( Z.buffer ) ); // eslint-disable-line no-console
console.log( w ); // eslint-disable-line no-console
