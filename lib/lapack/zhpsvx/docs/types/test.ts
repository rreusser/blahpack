/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zhpsvx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zhpsvx( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zhpsvx( 10 ); // $ExpectError
	zhpsvx( true ); // $ExpectError
	zhpsvx( false ); // $ExpectError
	zhpsvx( null ); // $ExpectError
	zhpsvx( undefined ); // $ExpectError
	zhpsvx( [] ); // $ExpectError
	zhpsvx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zhpsvx(); // $ExpectError
}
