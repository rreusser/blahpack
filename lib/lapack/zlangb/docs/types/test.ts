/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlangb = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlangb( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zlangb( 10 ); // $ExpectError
	zlangb( true ); // $ExpectError
	zlangb( false ); // $ExpectError
	zlangb( null ); // $ExpectError
	zlangb( undefined ); // $ExpectError
	zlangb( [] ); // $ExpectError
	zlangb( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlangb(); // $ExpectError
}
