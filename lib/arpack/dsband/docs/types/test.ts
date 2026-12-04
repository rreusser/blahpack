/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from ARPACK (arpack-ng 3.9.1), Copyright (c) 1996-2008 Rice
* University. Developed by D.C. Sorensen, R.B. Lehoucq, C. Yang, and
* K. Maschhoff, under the BSD-3-Clause license. See LICENSE.txt in the
* repository root for the full license text and upstream attribution.
*/

import dsband = require( './index' );


// TESTS //

// The function returns a number...
{
	dsband( 'column-major', true, 'all', new Int32Array( 6 ), 1, new Float64Array( 6 ), 1, new Float64Array( 48 ), 8, 0.0, 8, new Float64Array( 32 ), 4, new Float64Array( 32 ), 4, new Float64Array( 32 ), 4, 1, 1, 'LM', 'generalized', 2, 0.0, new Float64Array( 8 ), 1, 6, new Float64Array( 48 ), 8, new Int32Array( 11 ), 1, new Float64Array( 24 ), new Float64Array( 84 ), 84, new Int32Array( 8 ), 1 ); // $ExpectType number
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dsband(); // $ExpectError
}

// The strided method returns a number...
{
	dsband.strided( true, 'all', new Int32Array( 6 ), 1, 0, new Float64Array( 6 ), 1, 0, new Float64Array( 48 ), 1, 8, 0, 0.0, 8, new Float64Array( 32 ), 1, 4, 0, new Float64Array( 32 ), 1, 4, 0, new Float64Array( 32 ), 1, 4, 0, 1, 1, 'LM', 'generalized', 2, 0.0, new Float64Array( 8 ), 1, 0, 6, new Float64Array( 48 ), 1, 8, 0, new Int32Array( 11 ), 1, 0, new Float64Array( 24 ), 1, 0, new Float64Array( 84 ), 1, 0, 84, new Int32Array( 8 ), 1, 0, 1 ); // $ExpectType number
}

// The compiler throws an error if the strided method is provided an unsupported number of arguments...
{
	dsband.strided(); // $ExpectError
}
