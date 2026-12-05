/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import ztfttp = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	ztfttp( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	ztfttp( 10 ); // $ExpectError
	ztfttp( true ); // $ExpectError
	ztfttp( false ); // $ExpectError
	ztfttp( null ); // $ExpectError
	ztfttp( undefined ); // $ExpectError
	ztfttp( [] ); // $ExpectError
	ztfttp( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	ztfttp(); // $ExpectError
}
