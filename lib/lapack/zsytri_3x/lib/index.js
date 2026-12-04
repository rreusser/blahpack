/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import zsytri3x from './zsytri_3x.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zsytri3x, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zsytri3x & { strided: typeof strided }} */ ( zsytri3x );
export { strided };
