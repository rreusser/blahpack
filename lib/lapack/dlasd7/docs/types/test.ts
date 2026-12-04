/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasd7 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlasd7( 'column-major', 1, 3, 3, 0, new Float64Array( 7 ), 1, new Float64Array( 7 ), 1, new Float64Array( 7 ), 1, new Float64Array( 7 ), 1, new Float64Array( 7 ), 1, new Float64Array( 7 ), 1, new Float64Array( 7 ), 1, 0.5, 0.3, new Float64Array( 7 ), 1, new Int32Array( 7 ), 1, new Int32Array( 7 ), 1, new Int32Array( 7 ), 1, new Int32Array( 7 ), 1, new Int32Array( 14 ), 7, new Float64Array( 14 ), 7 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlasd7( '10' ); // $ExpectError
	dlasd7( true ); // $ExpectError
	dlasd7( false ); // $ExpectError
	dlasd7( null ); // $ExpectError
	dlasd7( undefined ); // $ExpectError
	dlasd7( [] ); // $ExpectError
	dlasd7( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlasd7(); // $ExpectError
}
