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
import zunml2 from './zunml2.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zunml2, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zunml2 & { strided: typeof strided }} */ ( zunml2 );
export { strided };
