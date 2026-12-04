/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlatbs = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlatbs( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zlatbs( '10' ); // $ExpectError
	zlatbs( true ); // $ExpectError
	zlatbs( false ); // $ExpectError
	zlatbs( null ); // $ExpectError
	zlatbs( undefined ); // $ExpectError
	zlatbs( [] ); // $ExpectError
	zlatbs( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlatbs(); // $ExpectError
}
