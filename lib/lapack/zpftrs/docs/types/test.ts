/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zpftrs = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zpftrs( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zpftrs( 10 ); // $ExpectError
	zpftrs( true ); // $ExpectError
	zpftrs( false ); // $ExpectError
	zpftrs( null ); // $ExpectError
	zpftrs( undefined ); // $ExpectError
	zpftrs( [] ); // $ExpectError
	zpftrs( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zpftrs(); // $ExpectError
}
