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
import zgetf2 from './zgetf2.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zgetf2, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zgetf2 & { strided: typeof strided }} */ ( zgetf2 );
export { strided };
