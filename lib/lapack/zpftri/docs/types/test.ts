/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zpftri = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zpftri( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zpftri( 10 ); // $ExpectError
	zpftri( true ); // $ExpectError
	zpftri( false ); // $ExpectError
	zpftri( null ); // $ExpectError
	zpftri( undefined ); // $ExpectError
	zpftri( [] ); // $ExpectError
	zpftri( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zpftri(); // $ExpectError
}
