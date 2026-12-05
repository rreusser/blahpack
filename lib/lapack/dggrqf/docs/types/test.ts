/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dggrqf = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dggrqf( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dggrqf( '10' ); // $ExpectError
	dggrqf( true ); // $ExpectError
	dggrqf( false ); // $ExpectError
	dggrqf( null ); // $ExpectError
	dggrqf( undefined ); // $ExpectError
	dggrqf( [] ); // $ExpectError
	dggrqf( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dggrqf(); // $ExpectError
}
