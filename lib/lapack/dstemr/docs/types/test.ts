/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dstemr = require( './index' );


// TESTS //

// The function returns a number...
{
	const d = new Float64Array( 4 );
	const e = new Float64Array( 4 );
	const m = new Int32Array( 1 );
	const w = new Float64Array( 4 );
	const Z = new Float64Array( 16 );
	const ISUPPZ = new Int32Array( 8 );
	const tryrac = new Uint8Array( 1 );
	dstemr( 'column-major', 'compute-vectors', 'all', 4, d, 1, e, 1, 0.0, 0.0, 1, 4, m, w, 1, Z, 4, 4, ISUPPZ, 1, tryrac, null, null ); // $ExpectType number
	dstemr.strided( 'compute-vectors', 'all', 4, d, 1, 0, e, 1, 0, 0.0, 0.0, 1, 4, m, w, 1, 0, Z, 1, 4, 0, 4, ISUPPZ, 1, 0, tryrac, new Float64Array( 72 ), 1, 0, new Int32Array( 40 ), 1, 0 ); // $ExpectType number
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dstemr(); // $ExpectError
	dstemr.strided(); // $ExpectError
}
