	// PROTOTYPE (ticket 0133 audit): reference per-element order (see dtrsm proto).
	const left = ( side === 'left' );
	const notrans = ( transa === 'no-transpose' );
	const asc = ( uplo !== 'upper' && left !== notrans );
	const rtPost = ( !left && !notrans ); // B(I,K) = ALPHA*B(I,K) after the solve
	const sB = ( scaleB && !rtPost );
	let i1;
	let sa;
	let sbb;

	for ( j = 0; j < nb && !ref; j += 2 ) {
		if ( !asc ) {
			for ( i0 = MM - 2; i0 >= rem; i0 -= 2 ) {
				pbT = ob + ( i0 * eb1 ) + ( j * eb2 );
				pbB = pbT + eb1;
				b0r = Bv[ pbT ]; b0i = Bv[ pbT + 1 ];
				b1r = Bv[ pbB ]; b1i = Bv[ pbB + 1 ];
				if ( sB ) {
					c00r = ( alphaR * b0r ) - ( alphaI * b0i ); c00i = ( alphaR * b0i ) + ( alphaI * b0r );
					c10r = ( alphaR * b1r ) - ( alphaI * b1i ); c10i = ( alphaR * b1i ) + ( alphaI * b1r );
				} else {
					c00r = b0r; c00i = b0i; c10r = b1r; c10i = b1i;
				}
				b0r = Bv[ pbT + eb2 ]; b0i = Bv[ pbT + eb2 + 1 ];
				b1r = Bv[ pbB + eb2 ]; b1i = Bv[ pbB + eb2 + 1 ];
				if ( sB ) {
					c01r = ( alphaR * b0r ) - ( alphaI * b0i ); c01i = ( alphaR * b0i ) + ( alphaI * b0r );
					c11r = ( alphaR * b1r ) - ( alphaI * b1i ); c11i = ( alphaR * b1i ) + ( alphaI * b1r );
				} else {
					c01r = b0r; c01i = b0i; c11r = b1r; c11i = b1i;
				}

				// Solved rows, far end first: l = MM-1 down to i0+2.
				kl = MM - i0 - 2;
				pa0 = oa + ( i0 * ea1 ) + ( ( MM - 1 ) * ea2 );
				pa1 = pa0 + ea1;
				pb0 = ob + ( ( MM - 1 ) * eb1 ) + ( j * eb2 );
				pb1 = pb0 + eb2;
				for ( l = 0; l < kl; l++ ) {
					pk = l * ea2;
					a0r = Av[ pa0 - pk ]; a0i = cs * Av[ pa0 - pk + 1 ];
					a1r = Av[ pa1 - pk ]; a1i = cs * Av[ pa1 - pk + 1 ];
					pl = l * eb1;
					b0r = Bv[ pb0 - pl ]; b0i = Bv[ pb0 - pl + 1 ];
					b1r = Bv[ pb1 - pl ]; b1i = Bv[ pb1 - pl + 1 ];
					c00r -= ( a0r * b0r ) - ( a0i * b0i ); c00i -= ( a0r * b0i ) + ( a0i * b0r );
					c01r -= ( a0r * b1r ) - ( a0i * b1i ); c01i -= ( a0r * b1i ) + ( a0i * b1r );
					c10r -= ( a1r * b0r ) - ( a1i * b0i ); c10i -= ( a1r * b0i ) + ( a1i * b0r );
					c11r -= ( a1r * b1r ) - ( a1i * b1i ); c11i -= ( a1r * b1i ) + ( a1i * b1r );
				}

				pdT = oa + ( i0 * ( ea1 + ea2 ) );
				pdB = pdT + ea1 + ea2;
				pu = oa + ( i0 * ea1 ) + ( ( i0 + 1 ) * ea2 );
				u01r = Av[ pu ]; u01i = cs * Av[ pu + 1 ];
				if ( nounit ) {
					d1r = Av[ pdB ]; d1i = cs * Av[ pdB + 1 ];
					d0r = Av[ pdT ]; d0i = cs * Av[ pdT + 1 ];
					if ( useRecip ) {
						cmplx.divTo( CDIV, 0, 1.0, 0.0, d1r, d1i ); r1r = CDIV[ 0 ]; r1i = CDIV[ 1 ];
						cmplx.divTo( CDIV, 0, 1.0, 0.0, d0r, d0i ); r0r = CDIV[ 0 ]; r0i = CDIV[ 1 ];
					}
				}
				// Column j:
				xr = c10r; xi = c10i;
				if ( nounit ) {
					if ( useRecip ) {
						x1r = ( r1r * xr ) - ( r1i * xi ); x1i = ( r1r * xi ) + ( r1i * xr );
					} else {
						cmplx.divTo( CDIV, 0, xr, xi, d1r, d1i ); x1r = CDIV[ 0 ]; x1i = CDIV[ 1 ];
					}
				} else {
					x1r = xr; x1i = xi;
				}
				xr = c00r - ( ( u01r * x1r ) - ( u01i * x1i ) );
				xi = c00i - ( ( u01r * x1i ) + ( u01i * x1r ) );
				if ( nounit ) {
					if ( useRecip ) {
						x0r = ( r0r * xr ) - ( r0i * xi ); x0i = ( r0r * xi ) + ( r0i * xr );
					} else {
						cmplx.divTo( CDIV, 0, xr, xi, d0r, d0i ); x0r = CDIV[ 0 ]; x0i = CDIV[ 1 ];
					}
				} else {
					x0r = xr; x0i = xi;
				}
				Bv[ pbT ] = x0r; Bv[ pbT + 1 ] = x0i;
				Bv[ pbB ] = x1r; Bv[ pbB + 1 ] = x1i;
				// Column j+1:
				pbT += eb2; pbB += eb2;
				xr = c11r; xi = c11i;
				if ( nounit ) {
					if ( useRecip ) {
						x1r = ( r1r * xr ) - ( r1i * xi ); x1i = ( r1r * xi ) + ( r1i * xr );
					} else {
						cmplx.divTo( CDIV, 0, xr, xi, d1r, d1i ); x1r = CDIV[ 0 ]; x1i = CDIV[ 1 ];
					}
				} else {
					x1r = xr; x1i = xi;
				}
				xr = c01r - ( ( u01r * x1r ) - ( u01i * x1i ) );
				xi = c01i - ( ( u01r * x1i ) + ( u01i * x1r ) );
				if ( nounit ) {
					if ( useRecip ) {
						x0r = ( r0r * xr ) - ( r0i * xi ); x0i = ( r0r * xi ) + ( r0i * xr );
					} else {
						cmplx.divTo( CDIV, 0, xr, xi, d0r, d0i ); x0r = CDIV[ 0 ]; x0i = CDIV[ 1 ];
					}
				} else {
					x0r = xr; x0i = xi;
				}
				Bv[ pbT ] = x0r; Bv[ pbT + 1 ] = x0i;
				Bv[ pbB ] = x1r; Bv[ pbB + 1 ] = x1i;
			}
			i1 = rem;
		} else {
			i1 = MM;
		}
		// One row at a time, two columns (1x2 kernel).
		for ( i = i1 - 1; i >= 0; i-- ) {
			pbT = ob + ( i * eb1 ) + ( j * eb2 );
			b0r = Bv[ pbT ]; b0i = Bv[ pbT + 1 ];
			b1r = Bv[ pbT + eb2 ]; b1i = Bv[ pbT + eb2 + 1 ];
			if ( sB ) {
				t0r = ( alphaR * b0r ) - ( alphaI * b0i ); t0i = ( alphaR * b0i ) + ( alphaI * b0r );
				t1r = ( alphaR * b1r ) - ( alphaI * b1i ); t1i = ( alphaR * b1i ) + ( alphaI * b1r );
			} else {
				t0r = b0r; t0i = b0i; t1r = b1r; t1i = b1i;
			}
			if ( asc ) {
				pa = oa + ( i * ea1 ) + ( ( i + 1 ) * ea2 );
				pb = ob + ( ( i + 1 ) * eb1 ) + ( j * eb2 );
				sa = ea2;
				sbb = eb1;
			} else {
				pa = oa + ( i * ea1 ) + ( ( MM - 1 ) * ea2 );
				pb = ob + ( ( MM - 1 ) * eb1 ) + ( j * eb2 );
				sa = -ea2;
				sbb = -eb1;
			}
			for ( l = i + 1; l < MM; l++ ) {
				ar = Av[ pa ]; ai = cs * Av[ pa + 1 ];
				pa += sa;
				br = Bv[ pb ]; bi = Bv[ pb + 1 ];
				t0r -= ( ar * br ) - ( ai * bi ); t0i -= ( ar * bi ) + ( ai * br );
				br = Bv[ pb + eb2 ]; bi = Bv[ pb + eb2 + 1 ];
				t1r -= ( ar * br ) - ( ai * bi ); t1i -= ( ar * bi ) + ( ai * br );
				pb += sbb;
			}
			if ( nounit ) {
				pdT = oa + ( i * ( ea1 + ea2 ) );
				d0r = Av[ pdT ]; d0i = cs * Av[ pdT + 1 ];
				if ( useRecip ) {
					cmplx.divTo( CDIV, 0, 1.0, 0.0, d0r, d0i ); r0r = CDIV[ 0 ]; r0i = CDIV[ 1 ];
					xr = t0r; xi = t0i;
					t0r = ( r0r * xr ) - ( r0i * xi ); t0i = ( r0r * xi ) + ( r0i * xr );
					xr = t1r; xi = t1i;
					t1r = ( r0r * xr ) - ( r0i * xi ); t1i = ( r0r * xi ) + ( r0i * xr );
				} else {
					cmplx.divTo( CDIV, 0, t0r, t0i, d0r, d0i ); t0r = CDIV[ 0 ]; t0i = CDIV[ 1 ];
					cmplx.divTo( CDIV, 0, t1r, t1i, d0r, d0i ); t1r = CDIV[ 0 ]; t1i = CDIV[ 1 ];
				}
			}
			Bv[ pbT ] = t0r; Bv[ pbT + 1 ] = t0i;
			Bv[ pbT + eb2 ] = t1r; Bv[ pbT + eb2 + 1 ] = t1i;
		}
		if ( verify && j === 0 && hasNonFinite( MM, 2, Bv, eb1, eb2, ob ) ) {
			ref = true;
		}
	}

	// Remainder columns [nb, NN): one column at a time.
	for ( j = nb; j < NN && !ref; j++ ) {
		for ( i = MM - 1; i >= 0; i-- ) {
			pbT = ob + ( i * eb1 ) + ( j * eb2 );
			b0r = Bv[ pbT ]; b0i = Bv[ pbT + 1 ];
			if ( sB ) {
				t0r = ( alphaR * b0r ) - ( alphaI * b0i ); t0i = ( alphaR * b0i ) + ( alphaI * b0r );
			} else {
				t0r = b0r; t0i = b0i;
			}
			if ( asc ) {
				pa = oa + ( i * ea1 ) + ( ( i + 1 ) * ea2 );
				pb = ob + ( ( i + 1 ) * eb1 ) + ( j * eb2 );
				sa = ea2;
				sbb = eb1;
			} else {
				pa = oa + ( i * ea1 ) + ( ( MM - 1 ) * ea2 );
				pb = ob + ( ( MM - 1 ) * eb1 ) + ( j * eb2 );
				sa = -ea2;
				sbb = -eb1;
			}
			for ( l = i + 1; l < MM; l++ ) {
				ar = Av[ pa ]; ai = cs * Av[ pa + 1 ];
				pa += sa;
				br = Bv[ pb ]; bi = Bv[ pb + 1 ];
				t0r -= ( ar * br ) - ( ai * bi );
				t0i -= ( ar * bi ) + ( ai * br );
				pb += sbb;
			}
			if ( nounit ) {
				pdT = oa + ( i * ( ea1 + ea2 ) );
				d0r = Av[ pdT ]; d0i = cs * Av[ pdT + 1 ];
				if ( useRecip ) {
					cmplx.divTo( CDIV, 0, 1.0, 0.0, d0r, d0i ); r0r = CDIV[ 0 ]; r0i = CDIV[ 1 ];
					xr = t0r; xi = t0i;
					t0r = ( r0r * xr ) - ( r0i * xi ); t0i = ( r0r * xi ) + ( r0i * xr );
				} else {
					cmplx.divTo( CDIV, 0, t0r, t0i, d0r, d0i ); t0r = CDIV[ 0 ]; t0i = CDIV[ 1 ];
				}
			}
			Bv[ pbT ] = t0r; Bv[ pbT + 1 ] = t0i;
		}
		if ( verify && j === 0 && hasNonFinite( MM, 1, Bv, eb1, eb2, ob ) ) {
			ref = true;
		}
	}
	// Right side, transpose: ALPHA applied to each solved column at the end
	// (`IF (ALPHA.NE.ONE) B(I,K) = ALPHA*B(I,K)`).
	if ( !ref && rtPost && ( alphaR !== 1.0 || alphaI !== 0.0 ) ) {
		for ( j = 0; j < NN; j++ ) {
			for ( i = 0; i < MM; i++ ) {
				pb = ob + ( i * eb1 ) + ( j * eb2 );
				br = Bv[ pb ]; bi = Bv[ pb + 1 ];
				Bv[ pb ] = ( alphaR * br ) - ( alphaI * bi );
				Bv[ pb + 1 ] = ( alphaR * bi ) + ( alphaI * br );
			}
		}
	}
