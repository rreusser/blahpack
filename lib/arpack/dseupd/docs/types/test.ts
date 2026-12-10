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

import dseupd from './index';


// TESTS //

// The function returns a number...
{
	const select = [ false, false, false, false ];
	const iparam = [ 0, 0, 0, 0, 0, 0, 1 ];
	const ipntr = [ 0, 0, 0, 44, 0, 8, 12, 0, 0, 0, 32 ];
	dseupd( true, 'all', select, 1, new Float64Array( 2 ), 1, new Float64Array( 8 ), 2, 0.0, 'standard', 2, 'LM', 2, 0.0, new Float64Array( 2 ), 1, 4, new Float64Array( 8 ), 2, iparam, 1, ipntr, 1, new Float64Array( 4 ), 1, new Float64Array( 48 ), 1, 48 ); // $ExpectType number
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dseupd(); // $ExpectError
}

// The strided method returns a number...
{
	const select = [ false, false, false, false ];
	const iparam = [ 0, 0, 0, 0, 0, 0, 1 ];
	const ipntr = [ 0, 0, 0, 44, 0, 8, 12, 0, 0, 0, 32 ];
	dseupd.strided( true, 'all', select, 1, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 8 ), 1, 2, 0, 0.0, 'standard', 2, 'LM', 2, 0.0, new Float64Array( 2 ), 1, 0, 4, new Float64Array( 8 ), 1, 2, 0, iparam, 1, 0, ipntr, 1, 0, new Float64Array( 4 ), 1, 0, new Float64Array( 48 ), 1, 0, 48 ); // $ExpectType number
}

// The compiler throws an error if the strided method is provided an unsupported number of arguments...
{
	dseupd.strided(); // $ExpectError
}
