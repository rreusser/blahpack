/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zscal = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zscal( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zscal( '10' ); // $ExpectError
	zscal( true ); // $ExpectError
	zscal( false ); // $ExpectError
	zscal( null ); // $ExpectError
	zscal( undefined ); // $ExpectError
	zscal( [] ); // $ExpectError
	zscal( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zscal(); // $ExpectError
}
