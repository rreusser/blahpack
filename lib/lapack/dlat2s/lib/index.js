/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import { setNonEnumerableReadOnly as setReadOnly } from '../../../util.js';
import dlat2s from './dlat2s.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dlat2s, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dlat2s & { strided: typeof strided }} */ ( dlat2s );
export { strided };
