/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlansy = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlansy( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zlansy( 10 ); // $ExpectError
	zlansy( true ); // $ExpectError
	zlansy( false ); // $ExpectError
	zlansy( null ); // $ExpectError
	zlansy( undefined ); // $ExpectError
	zlansy( [] ); // $ExpectError
	zlansy( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlansy(); // $ExpectError
}
