/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dtftri = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dtftri( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dtftri( 10 ); // $ExpectError
	dtftri( true ); // $ExpectError
	dtftri( false ); // $ExpectError
	dtftri( null ); // $ExpectError
	dtftri( undefined ); // $ExpectError
	dtftri( [] ); // $ExpectError
	dtftri( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dtftri(); // $ExpectError
}
