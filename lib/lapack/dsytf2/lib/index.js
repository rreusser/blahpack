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
import dsytf2 from './dsytf2.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dsytf2, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dsytf2 & { strided: typeof strided }} */ ( dsytf2 );
export { strided };
