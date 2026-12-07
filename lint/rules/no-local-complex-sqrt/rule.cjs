'use strict';

// Disallow computing a complex square root anywhere but `lib/cmplx.js`.
//
// Fortran's `SQRT( Z )` of a COMPLEX*16 value calls libm's `csqrt`.
// `cmplx.sqrtTo( out, o, re, im )` in lib/cmplx.js reproduces it bit for bit,
// signed zeros and special values included (ticket 0149). Local copies were the
// textbook `t = sqrt( ( |re| + |z| ) / 2 )`, which loses the sign of a zero
// imaginary part (`SQRT( (-4, -0) )` is `(0, -2)`), the branch for a real part
// of -0, and libm's rounding.
//
// The rule reports `Math.sqrt( ( Math.abs( A ) + R ) / 2 )` (or `* 0.5`,
// `0.5 * ( ... )`, either order of the sum): half of a magnitude plus a
// modulus under a square root is the real-valued core of the textbook complex
// square root, and no real-valued reference formula has that shape.

var EXEMPT = /(^|\/)lib\/cmplx(\.test)?\.js$/;

// zlaqr0 and zlaqr4 keep their `SQRT( -DET )` in the two-shift fallback no test
// can reach, so the value-mutant gate cannot accept a change there (ticket 0151).
var UNREACHED = /(^|\/)lib\/lapack\/zlaqr[04]\/lib\/base\.js$/;

var rule = {
	'meta': {
		'docs': {
			'description': 'disallow complex square roots outside `cmplx.sqrtTo`'
		},
		'messages': {
			'local': '`{{expr}}` is the core of a local complex square root. Use `cmplx.sqrtTo( out, o, re, im )` from lib/cmplx.js, which matches gfortran\'s SQRT bit for bit, signed zeros included, and allocates nothing (ticket 0149).'
		},
		'schema': [],
		'type': 'problem'
	},
	'create': function main( context ) {
		var filename = ( context.filename || context.getFilename() ).replace( /\\/g, '/' );
		var sourceCode = context.sourceCode || context.getSourceCode();

		if ( EXEMPT.test( filename ) || UNREACHED.test( filename ) ) {
			return {};
		}

		function isMathCall( node, name ) {
			return node && node.type === 'CallExpression' && node.callee.type === 'MemberExpression' && !node.callee.computed && node.callee.object.type === 'Identifier' && node.callee.object.name === 'Math' && node.callee.property.name === name;
		}

		function isNumber( node, value ) {
			return node && node.type === 'Literal' && node.value === value;
		}

		// The sum S of `S / 2`, `S * 0.5` or `0.5 * S`, or null.
		function halved( node ) {
			if ( node.type !== 'BinaryExpression' ) {
				return null;
			}
			if ( node.operator === '/' && isNumber( node.right, 2 ) ) {
				return node.left;
			}
			if ( node.operator === '*' && isNumber( node.right, 0.5 ) ) {
				return node.left;
			}
			if ( node.operator === '*' && isNumber( node.left, 0.5 ) ) {
				return node.right;
			}
			return null;
		}

		function isModulusLike( node ) {
			// `hypot( a, b )`, `Math.hypot( a, b )`, `cabs( ... )`, or a name holding one
			if ( node.type === 'Identifier' ) {
				return true;
			}
			if ( node.type === 'CallExpression' ) {
				return true;
			}
			return false;
		}

		return {
			'CallExpression': function check( node ) {
				var sum;
				if ( !isMathCall( node, 'sqrt' ) || node.arguments.length !== 1 ) {
					return;
				}
				sum = halved( node.arguments[ 0 ] );
				if ( !sum || sum.type !== 'BinaryExpression' || sum.operator !== '+' ) {
					return;
				}
				if ( ( isMathCall( sum.left, 'abs' ) && isModulusLike( sum.right ) ) || ( isMathCall( sum.right, 'abs' ) && isModulusLike( sum.left ) ) ) {
					context.report({
						'node': node,
						'messageId': 'local',
						'data': {
							'expr': sourceCode.getText( node )
						}
					});
				}
			}
		};
	}
};

module.exports = rule;
