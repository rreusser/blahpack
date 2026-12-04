/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlantp = require( './index' );


// TESTS //

// The function returns a number...
{
	zlantp( 'no-transpose' ); // $ExpectType number
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zlantp( 10 ); // $ExpectError
	zlantp( true ); // $ExpectError
	zlantp( false ); // $ExpectError
	zlantp( null ); // $ExpectError
	zlantp( undefined ); // $ExpectError
	zlantp( [] ); // $ExpectError
	zlantp( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlantp(); // $ExpectError
}
