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
import dgelq2 from './dgelq2.js';
import strided from './strided.js';


// MAIN //

setReadOnly( dgelq2, 'strided', strided );


// EXPORTS //

export default /** @type {typeof dgelq2 & { strided: typeof strided }} */ ( dgelq2 );
export { strided };
