/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable camelcase, no-mixed-operators, require-jsdoc, stdlib/jsdoc-private-annotation */

// MODULES //

import bench from '@stdlib/bench/lib/index.js';
import uniform from '@stdlib/random/array/uniform/lib/index.js';
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import { format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import dgbtrf from '../../dgbtrf/lib/base.js';
import dla_gbrcond from './../lib/strided.js';


// VARIABLES //

const pkg = pkgJson.name;
/** @type {{ dtype: 'float64' }} */
const options = {
	'dtype': 'float64'
};


// FUNCTIONS //

/**
* Creates a benchmark function.
*
* @private
* @param {PositiveInteger} N - matrix order
* @returns {Function} benchmark function
*/
function createBenchmark( N ) {
	/** @type {number} */
	let KL;
	/** @type {number} */
	let KU;

	KL = 2;
	KU = 2;
	if ( KL >= N ) {
		KL = N - 1;
	}
	if ( KU >= N ) {
		KU = N - 1;
	}
	const LDAB = KL + KU + 1;
	const LDAFB = 2 * KL + KU + 1;

	const AB = uniform( LDAB * N, -10.0, 10.0, options );
	const AFB = new Float64Array( LDAFB * N );
	const IPIV = new Int32Array( N );
	const c = uniform( N, 0.1, 10.0, options );
	const WORK = new Float64Array( 5 * N );
	const IWORK = new Int32Array( N );

	// Copy AB into AFB at the appropriate offset and factor
	copyBandToFact( N, KL, KU, AB, LDAB, AFB, LDAFB );
	dgbtrf( N, N, KL, KU, AFB, 1, LDAFB, 0, IPIV, 1, 0 );

	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		let y, i;

		b.tic();
		for ( i = 0; i < b.iterations; i++ ) {
			y = dla_gbrcond( 'no-transpose', N, KL, KU, AB, 1, LDAB, 0, AFB, 1, LDAFB, 0, IPIV, 1, 0, 1, c, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
			if ( y !== y ) {
				b.fail( 'should not return NaN' );
			}
		}
		b.toc();
		if ( y !== y ) {
			b.fail( 'should not return NaN' );
		}
		b.pass( 'benchmark finished' );
		b.end();
	}
}

/**
* Copies band matrix AB into the factored storage AFB.
*
* @private
* @param {integer} N - matrix order
* @param {integer} KL - subdiagonals
* @param {integer} KU - superdiagonals
* @param {Float64Array} AB - source band matrix
* @param {integer} LDAB - leading dim of AB
* @param {Float64Array} AFB - destination factored storage
* @param {integer} LDAFB - leading dim of AFB
*/
function copyBandToFact( N, KL, KU, AB, LDAB, AFB, LDAFB ) {
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < LDAB; i++ ) {
			AFB[ (j * LDAFB) + KL + i ] = AB[ (j * LDAB) + i ];
		}
	}
}


// MAIN //

/**
* Main execution sequence.
*
* @private
*/
function main() {
	let len, f, i;

	const min = 1; // 10^min
	const max = 3; // 10^max

	for ( i = min; i <= max; i++ ) {
		len = pow( 10, i );
		f = createBenchmark( len );
		bench( format( '%s:strided:len=%d', pkg, len ), f );
	}
}

main();
