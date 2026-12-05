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
import dlarscl2 from './dlarscl2.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dlarscl2, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dlarscl2 & { strided: typeof strided }} */ ( dlarscl2 );
export { strided };
