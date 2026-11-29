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
import dorg2l from './dorg2l.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dorg2l, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dorg2l & { strided: typeof strided }} */ ( dorg2l );
export { strided };
