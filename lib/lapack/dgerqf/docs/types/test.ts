/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgerqf = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dgerqf( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dgerqf( '10' ); // $ExpectError
	dgerqf( true ); // $ExpectError
	dgerqf( false ); // $ExpectError
	dgerqf( null ); // $ExpectError
	dgerqf( undefined ); // $ExpectError
	dgerqf( [] ); // $ExpectError
	dgerqf( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dgerqf(); // $ExpectError
}
