/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import ilaenv = require( './index' );


// TESTS //

// The function returns a number...
{
	ilaenv( 1, 'X', 'X', 1, 1, 1, 1 ); // $ExpectType number
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	ilaenv( '1', 'X', 'X', 1, 1, 1, 1 ); // $ExpectError
	ilaenv( true, 'X', 'X', 1, 1, 1, 1 ); // $ExpectError
	ilaenv( null, 'X', 'X', 1, 1, 1, 1 ); // $ExpectError
	ilaenv( [], 'X', 'X', 1, 1, 1, 1 ); // $ExpectError
	ilaenv( {}, 'X', 'X', 1, 1, 1, 1 ); // $ExpectError
}

// The compiler throws an error if the function is provided a second argument which is not a string...
{
	ilaenv( 1, 1, 'X', 1, 1, 1, 1 ); // $ExpectError
	ilaenv( 1, true, 'X', 1, 1, 1, 1 ); // $ExpectError
	ilaenv( 1, null, 'X', 1, 1, 1, 1 ); // $ExpectError
	ilaenv( 1, [], 'X', 1, 1, 1, 1 ); // $ExpectError
	ilaenv( 1, {}, 'X', 1, 1, 1, 1 ); // $ExpectError
}

// The compiler throws an error if the function is provided a third argument which is not a string...
{
	ilaenv( 1, 'X', 1, 1, 1, 1, 1 ); // $ExpectError
	ilaenv( 1, 'X', true, 1, 1, 1, 1 ); // $ExpectError
	ilaenv( 1, 'X', null, 1, 1, 1, 1 ); // $ExpectError
	ilaenv( 1, 'X', [], 1, 1, 1, 1 ); // $ExpectError
	ilaenv( 1, 'X', {}, 1, 1, 1, 1 ); // $ExpectError
}

// The compiler throws an error if the function is provided a fourth argument which is not a number...
{
	ilaenv( 1, 'X', 'X', '1', 1, 1, 1 ); // $ExpectError
	ilaenv( 1, 'X', 'X', true, 1, 1, 1 ); // $ExpectError
	ilaenv( 1, 'X', 'X', null, 1, 1, 1 ); // $ExpectError
	ilaenv( 1, 'X', 'X', [], 1, 1, 1 ); // $ExpectError
	ilaenv( 1, 'X', 'X', {}, 1, 1, 1 ); // $ExpectError
}

// The compiler throws an error if the function is provided a fifth argument which is not a number...
{
	ilaenv( 1, 'X', 'X', 1, '1', 1, 1 ); // $ExpectError
	ilaenv( 1, 'X', 'X', 1, true, 1, 1 ); // $ExpectError
	ilaenv( 1, 'X', 'X', 1, null, 1, 1 ); // $ExpectError
	ilaenv( 1, 'X', 'X', 1, [], 1, 1 ); // $ExpectError
	ilaenv( 1, 'X', 'X', 1, {}, 1, 1 ); // $ExpectError
}

// The compiler throws an error if the function is provided a sixth argument which is not a number...
{
	ilaenv( 1, 'X', 'X', 1, 1, '1', 1 ); // $ExpectError
	ilaenv( 1, 'X', 'X', 1, 1, true, 1 ); // $ExpectError
	ilaenv( 1, 'X', 'X', 1, 1, null, 1 ); // $ExpectError
	ilaenv( 1, 'X', 'X', 1, 1, [], 1 ); // $ExpectError
	ilaenv( 1, 'X', 'X', 1, 1, {}, 1 ); // $ExpectError
}

// The compiler throws an error if the function is provided a seventh argument which is not a number...
{
	ilaenv( 1, 'X', 'X', 1, 1, 1, '1' ); // $ExpectError
	ilaenv( 1, 'X', 'X', 1, 1, 1, true ); // $ExpectError
	ilaenv( 1, 'X', 'X', 1, 1, 1, null ); // $ExpectError
	ilaenv( 1, 'X', 'X', 1, 1, 1, [] ); // $ExpectError
	ilaenv( 1, 'X', 'X', 1, 1, 1, {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	ilaenv(); // $ExpectError
	ilaenv( 1, 'X', 'X', 1, 1, 1 ); // $ExpectError
	ilaenv( 1, 'X', 'X', 1, 1, 1, 1, 1 ); // $ExpectError
}

// The `strided` method returns a number...
{
	ilaenv.strided( 1, 'X', 'X', 1, 1, 1, 1 ); // $ExpectType number
}

// The compiler throws an error if the `strided` method is provided an unsupported number of arguments...
{
	ilaenv.strided(); // $ExpectError
	ilaenv.strided( 1, 'X', 'X', 1, 1, 1, 1, 1 ); // $ExpectError
}
