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

import dsortr from './index';


// TESTS //

// The function returns void...
{
	dsortr( 'LM', true, 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1 ); // $ExpectType void
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dsortr(); // $ExpectError
}

// The strided method returns void...
{
	dsortr.strided( 'LM', true, 2, new Float64Array( 4 ), 1, 0, new Float64Array( 4 ), 1, 0 ); // $ExpectType void
}

// The compiler throws an error if the strided method is provided an unsupported number of arguments...
{
	dsortr.strided(); // $ExpectError
}
