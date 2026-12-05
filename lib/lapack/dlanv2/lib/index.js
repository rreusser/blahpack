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
import dlanv2 from './dlanv2.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dlanv2, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dlanv2 & { strided: typeof strided }} */ ( dlanv2 );
export { strided };
