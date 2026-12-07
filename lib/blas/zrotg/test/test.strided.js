/* eslint-disable no-restricted-syntax */

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zrotg from './../lib/strided.js';
import { reinterpret } from '../../../util.js';
import { assertReference, EXACT_ONLY } from '../../../../test/harness/exact.js';


// FIXTURES //

import gZero from './fixtures/g_zero.json' with { type: 'json' };
import fZeroGReal from './fixtures/f_zero_g_real.json' with { type: 'json' };
import fZeroGRealNeg from './fixtures/f_zero_g_real_neg.json' with { type: 'json' };
import fZeroGImag from './fixtures/f_zero_g_imag.json' with { type: 'json' };
import fZeroGImagNeg from './fixtures/f_zero_g_imag_neg.json' with { type: 'json' };
import fZeroGeneral from './fixtures/f_zero_general.json' with { type: 'json' };
import fZeroScaled from './fixtures/f_zero_scaled.json' with { type: 'json' };
import fZeroScaledTiny from './fixtures/f_zero_scaled_tiny.json' with { type: 'json' };
import unscaled1 from './fixtures/unscaled_1.json' with { type: 'json' };
import unscaled2 from './fixtures/unscaled_2.json' with { type: 'json' };
import unscaled3 from './fixtures/unscaled_3.json' with { type: 'json' };
import unscaled4 from './fixtures/unscaled_4.json' with { type: 'json' };
import unscaledGeneral1 from './fixtures/unscaled_general_1.json' with { type: 'json' };
import unscaledGeneral2 from './fixtures/unscaled_general_2.json' with { type: 'json' };
import unscaledSmallF2 from './fixtures/unscaled_small_f2.json' with { type: 'json' };
import unscaledF2LtH2Safmin from './fixtures/unscaled_f2_lt_h2_safmin.json' with { type: 'json' };
import unscaledH2Large from './fixtures/unscaled_h2_large.json' with { type: 'json' };
import scaledSame from './fixtures/scaled_same.json' with { type: 'json' };
import scaledSeparate from './fixtures/scaled_separate.json' with { type: 'json' };
import scaledSeparate2 from './fixtures/scaled_separate_2.json' with { type: 'json' };
import scaledTinyBoth from './fixtures/scaled_tiny_both.json' with { type: 'json' };
import scaledCcFallback from './fixtures/scaled_cc_fallback.json' with { type: 'json' };
import scaledGeneral from './fixtures/scaled_general.json' with { type: 'json' };
import scaledBigF from './fixtures/scaled_big_f.json' with { type: 'json' };
import scaledSmallF2 from './fixtures/scaled_small_f2.json' with { type: 'json' };
import scaledSmallF22 from './fixtures/scaled_small_f2_2.json' with { type: 'json' };
import scaledF2LtH2Safmin from './fixtures/scaled_f2_lt_h2_safmin.json' with { type: 'json' };
import scaledF2LtH2Safmin2 from './fixtures/scaled_f2_lt_h2_safmin_2.json' with { type: 'json' };
import scaledGInf from './fixtures/scaled_g_inf.json' with { type: 'json' };


// TESTS //

test( 'zrotg: smoke (3+0i, 4+0i) produces real cosine 0.6 and sine 0.8', function t() {
	const a = new Complex128Array( [ 3.0, 0.0 ] );
	const b = new Complex128Array( [ 4.0, 0.0 ] );
	const c = new Float64Array( 1 );
	const s = new Complex128Array( 1 );
	zrotg( a, 0, b, 0, c, 0, s, 0 );
	const sFlat = new Float64Array( s.buffer );
	assert.ok( Math.abs( c[ 0 ] - 0.6 ) < 1e-12, 'c ≈ 0.6, got ' + c[ 0 ] );
	assert.ok( Math.abs( sFlat[ 0 ] - 0.8 ) < 1e-12, 's_re ≈ 0.8, got ' + sFlat[ 0 ] );
});

test( 'zrotg: matches the reference in every branch with signed zeros, bit for bit in the reference-exact mode (ticket 0152)', function t() {
	const cases = [
		[ 1.0, -0.0, -0.0, -0.0, gZero ],
		[ -0.0, -0.0, 2.0, 0.0, fZeroGReal ],
		[ 0.0, 0.0, -2.0, -0.0, fZeroGRealNeg ],
		[ -0.0, 0.0, 0.0, 3.0, fZeroGImag ],
		[ 0.0, -0.0, -0.0, -3.0, fZeroGImagNeg ],
		[ 0.0, 0.0, 3.0, -4.0, fZeroGeneral ],
		[ 0.0, 0.0, 1.0e200, -1.0e200, fZeroScaled ],
		[ 0.0, 0.0, 1.0e-160, -3.0e-160, fZeroScaledTiny ],
		[ -0.0, 3.0, 4.0, -0.0, unscaled1 ],
		[ 3.0, -0.0, 4.0, 0.0, unscaled2 ],
		[ -3.0, -0.0, -0.0, 4.0, unscaled3 ],
		[ -0.0, -3.0, -4.0, -0.0, unscaled4 ],
		[ 1.5, -2.5, -0.7, 0.3, unscaledGeneral1 ],
		[ 3.0, 4.0, 5.0, 12.0, unscaledGeneral2 ],
		[ 1.0e-150, -0.0, 1.0, -0.0, unscaledSmallF2 ],
		[ 2.0e-154, -0.0, 1.0e100, -0.0, unscaledF2LtH2Safmin ],
		[ 1.0, -0.0, 1.0e150, -0.0, unscaledH2Large ],
		[ 1.0e200, -0.0, -0.0, 1.0e200, scaledSame ],
		[ 1.0e-200, -0.0, 1.0e200, -0.0, scaledSeparate ],
		[ 1.0e-200, 1.0e-200, -1.0e200, 0.0, scaledSeparate2 ],
		[ 1.0e-160, -0.0, -0.0, 2.0e-160, scaledTinyBoth ],
		[ 2.2250738585072014e-318, -0.0, 1.0, -0.0, scaledCcFallback ],
		[ 1.0e-200, 1.0e-200, 2.0, 3.0, scaledGeneral ],
		[ 1.0e200, -0.0, 1.0e-200, -0.0, scaledBigF ],
		[ 1.0e110, -2.0e110, 3.0e200, 1.0e200, scaledSmallF2 ],
		[ 1.0e110, -0.0, -0.0, 1.0e200, scaledSmallF22 ],
		[ 1.6e46, -0.0, 1.0e200, 1.0e200, scaledF2LtH2Safmin ],
		[ 1.5e46, -1.0e46, -1.0e200, 1.0e200, scaledF2LtH2Safmin2 ]
	];
	cases.forEach( function check( row ) {
		const tc = row[ 4 ];
		const a = new Complex128Array( [ row[ 0 ], row[ 1 ] ] );
		const b = new Complex128Array( [ row[ 2 ], row[ 3 ] ] );
		const c = new Float64Array( 1 );
		const s = new Complex128Array( 1 );
		zrotg( a, 0, b, 0, c, 0, s, 0 );
		assertReference( Array.from( reinterpret( a, 0 ) ).concat( c[ 0 ], Array.from( reinterpret( s, 0 ) ) ), tc.r.concat( tc.c, tc.s ), tc.name );
	});
});

// The scaled c < SAFMIN branch (r = fs*( h2/d )) is reached only by an infinite b. The reference divides b by the
// real u as the complex division by ( u, +0 ), whose imaginary part ( 0 - Inf*0 )/u is NaN, so every output is NaN; the
// componentwise default keeps gs = ( Inf, 0 ) and gives c = 0 (C6: Inf where the reference has NaN).
test( 'zrotg: an infinite b gives NaN in every output, as the reference (ticket 0152)', { 'skip': EXACT_ONLY }, function t() {
	const a = new Complex128Array( [ 1.0, -0.0 ] );
	const b = new Complex128Array( [ Infinity, 0.0 ] );
	const c = new Float64Array( 1 );
	const s = new Complex128Array( 1 );
	zrotg( a, 0, b, 0, c, 0, s, 0 );
	assertReference( Array.from( reinterpret( a, 0 ) ).concat( c[ 0 ], Array.from( reinterpret( s, 0 ) ) ), scaledGInf.r.concat( scaledGInf.c, scaledGInf.s ), scaledGInf.name );
});
