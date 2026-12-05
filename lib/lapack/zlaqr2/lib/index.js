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
import zlaqr2 from './zlaqr2.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zlaqr2, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zlaqr2 & { strided: typeof strided }} */ ( zlaqr2 );
export { strided };
