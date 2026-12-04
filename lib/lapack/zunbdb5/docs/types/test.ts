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
import zunbdb5 = require( './index' );


// TESTS //

// The function returns a number...
{
	zunbdb5( 'column-major', 2, 2, 1, new Complex128Array( 2 ), 1, new Complex128Array( 2 ), 1, new Complex128Array( 4 ), 2, new Complex128Array( 4 ), 2, new Complex128Array( 1 ), 1 ); // $ExpectType number
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zunbdb5(); // $ExpectError
}

// The strided method returns a number...
{
	zunbdb5.strided( 2, 2, 1, new Complex128Array( 2 ), 1, 0, new Complex128Array( 2 ), 1, 0, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 4 ), 1, 2, 0, new Complex128Array( 1 ), 1, 0 ); // $ExpectType number
}

// The compiler throws an error if the strided method is provided an unsupported number of arguments...
{
	zunbdb5.strided(); // $ExpectError
}
