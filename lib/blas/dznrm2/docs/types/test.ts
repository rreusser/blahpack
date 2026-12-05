/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dznrm2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dznrm2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dznrm2( '10' ); // $ExpectError
	dznrm2( true ); // $ExpectError
	dznrm2( false ); // $ExpectError
	dznrm2( null ); // $ExpectError
	dznrm2( undefined ); // $ExpectError
	dznrm2( [] ); // $ExpectError
	dznrm2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dznrm2(); // $ExpectError
}
