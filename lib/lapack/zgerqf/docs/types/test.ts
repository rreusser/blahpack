/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zgerqf = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zgerqf( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zgerqf( '10' ); // $ExpectError
	zgerqf( true ); // $ExpectError
	zgerqf( false ); // $ExpectError
	zgerqf( null ); // $ExpectError
	zgerqf( undefined ); // $ExpectError
	zgerqf( [] ); // $ExpectError
	zgerqf( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zgerqf(); // $ExpectError
}
