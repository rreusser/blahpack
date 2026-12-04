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

import dsaup2 = require( './index' );


// TESTS //

// The function returns a number...
{
	dsaup2( {}, new Int32Array( 1 ), 'standard', 4, 'LM', new Int32Array( 1 ), new Int32Array( 1 ), 0.0, new Float64Array( 4 ), 1, 1, 1, new Int32Array( 1 ), new Float64Array( 16 ), 4, new Float64Array( 8 ), 4, new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 16 ), 4, new Float64Array( 12 ), new Int32Array( 3 ), new Float64Array( 12 ), 1 ); // $ExpectType number
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dsaup2(); // $ExpectError
}

// The strided method returns a number...
{
	dsaup2.strided( {}, new Int32Array( 1 ), 'standard', 4, 'LM', new Int32Array( 1 ), new Int32Array( 1 ), 0.0, new Float64Array( 4 ), 1, 0, 1, 1, 1, new Int32Array( 1 ), new Float64Array( 16 ), 1, 4, 0, new Float64Array( 8 ), 1, 4, 0, new Float64Array( 4 ), 1, 0, new Float64Array( 4 ), 1, 0, new Float64Array( 16 ), 1, 4, 0, new Float64Array( 12 ), 1, 0, new Int32Array( 3 ), 1, 0, new Float64Array( 12 ), 1, 0, 1 ); // $ExpectType number
}

// The compiler throws an error if the strided method is provided an unsupported number of arguments...
{
	dsaup2.strided(); // $ExpectError
}
