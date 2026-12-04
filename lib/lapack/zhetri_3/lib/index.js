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
import zhetri3 from './zhetri_3.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zhetri3, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zhetri3 & { strided: typeof strided }} */ ( zhetri3 );
export { strided };
