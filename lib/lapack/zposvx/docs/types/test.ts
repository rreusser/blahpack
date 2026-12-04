/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zposvx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zposvx( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zposvx( 10 ); // $ExpectError
	zposvx( true ); // $ExpectError
	zposvx( false ); // $ExpectError
	zposvx( null ); // $ExpectError
	zposvx( undefined ); // $ExpectError
	zposvx( [] ); // $ExpectError
	zposvx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zposvx(); // $ExpectError
}
