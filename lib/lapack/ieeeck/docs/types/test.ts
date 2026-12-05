/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import ieeeck = require( './index' );


// TESTS //

// The function returns a number...
{
	ieeeck( 1, 1, 1 ); // $ExpectType number
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	ieeeck( '1', 1, 1 ); // $ExpectError
	ieeeck( true, 1, 1 ); // $ExpectError
	ieeeck( null, 1, 1 ); // $ExpectError
	ieeeck( [], 1, 1 ); // $ExpectError
	ieeeck( {}, 1, 1 ); // $ExpectError
}

// The compiler throws an error if the function is provided a second argument which is not a number...
{
	ieeeck( 1, '1', 1 ); // $ExpectError
	ieeeck( 1, true, 1 ); // $ExpectError
	ieeeck( 1, null, 1 ); // $ExpectError
	ieeeck( 1, [], 1 ); // $ExpectError
	ieeeck( 1, {}, 1 ); // $ExpectError
}

// The compiler throws an error if the function is provided a third argument which is not a number...
{
	ieeeck( 1, 1, '1' ); // $ExpectError
	ieeeck( 1, 1, true ); // $ExpectError
	ieeeck( 1, 1, null ); // $ExpectError
	ieeeck( 1, 1, [] ); // $ExpectError
	ieeeck( 1, 1, {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	ieeeck(); // $ExpectError
	ieeeck( 1, 1 ); // $ExpectError
	ieeeck( 1, 1, 1, 1 ); // $ExpectError
}

// The `strided` method returns a number...
{
	ieeeck.strided( 1, 1, 1 ); // $ExpectType number
}

// The compiler throws an error if the `strided` method is provided an unsupported number of arguments...
{
	ieeeck.strided(); // $ExpectError
	ieeeck.strided( 1, 1, 1, 1 ); // $ExpectError
}
