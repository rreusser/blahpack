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
import zlags2 from './zlags2.js';
import strided from './strided.js';


// MAIN //

setReadOnly( zlags2, 'strided', strided );


// EXPORTS //

export default /** @type {typeof zlags2 & { strided: typeof strided }} */ ( zlags2 );
export { strided };
