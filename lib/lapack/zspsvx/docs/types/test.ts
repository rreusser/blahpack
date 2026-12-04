/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zspsvx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zspsvx( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zspsvx( 10 ); // $ExpectError
	zspsvx( true ); // $ExpectError
	zspsvx( false ); // $ExpectError
	zspsvx( null ); // $ExpectError
	zspsvx( undefined ); // $ExpectError
	zspsvx( [] ); // $ExpectError
	zspsvx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zspsvx(); // $ExpectError
}
