/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array = require( '@stdlib/array/complex128' );
import zlatsqr = require( './index' );


// TESTS //

// The function returns a number...
{
	zlatsqr( 'row-major', 4, 2, 8, 2, new Complex128Array( 8 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 4 ) ); // $ExpectType number
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlatsqr(); // $ExpectError
}

// The strided method returns a number...
{
	zlatsqr.strided( 4, 2, 8, 2, new Complex128Array( 8 ), 1, 4, 0, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 4 ), 1, 0 ); // $ExpectType number
}

// The compiler throws an error if the strided method is provided an unsupported number of arguments...
{
	zlatsqr.strided(); // $ExpectError
}
