/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dnrm2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dnrm2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dnrm2( '10' ); // $ExpectError
	dnrm2( true ); // $ExpectError
	dnrm2( false ); // $ExpectError
	dnrm2( null ); // $ExpectError
	dnrm2( undefined ); // $ExpectError
	dnrm2( [] ); // $ExpectError
	dnrm2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dnrm2(); // $ExpectError
}
