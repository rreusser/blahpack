/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array = require( '@stdlib/array/complex128' );
import zlarf1f = require( './index' );


// TESTS //

// The function returns a Complex128Array...
{
	const v = new Complex128Array( 3 );
	const tau = new Complex128Array( 1 );
	const C = new Complex128Array( 9 );
	zlarf1f( 'column-major', 'left', 3, 3, v, 1, tau, C, 3, null ); // $ExpectType Complex128Array
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlarf1f(); // $ExpectError
}
