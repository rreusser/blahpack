/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsytrfRk = require( './index' );


// TESTS //

// The function returns a number...
{
	dsytrfRk( 'row-major', 'upper', 2, new Float64Array( 4 ), 2, new Float64Array( 2 ), 1, new Int32Array( 2 ), 1 ); // $ExpectType number
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dsytrfRk(); // $ExpectError
}

// The strided method returns a number...
{
	dsytrfRk.strided( 'upper', 2, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 2 ), 1, 0, new Int32Array( 2 ), 1, 0 ); // $ExpectType number
}

// The compiler throws an error if the strided method is provided an unsupported number of arguments...
{
	dsytrfRk.strided(); // $ExpectError
}
