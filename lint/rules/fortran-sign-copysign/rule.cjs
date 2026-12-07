'use strict';

// Require every Fortran `SIGN( A, B )` to be translated with `copysign` from lib/util.js.
//
// gfortran's SIGN (and DSIGN) is C `copysign`: it follows the sign bit of B,
// so `SIGN( 2, -0D0 )` is -2. Translations wrote `( Math.sign( b ) || 1 ) * |a|`,
// `b >= 0 ? |a| : -|a|` and `b < 0 ? -|a| : |a|`, which take -0 as positive,
// and `b > 0 ? a : -a`, which takes +0 as negative (ticket 0153).
//
// The rule reports:
//
// - any `Math.sign( ... )` in module code: every use was a SIGN translation;
// - a local function named `sign`, `dsign`, `fsign` or `copysign`;
// - a base.js that calls `copysign` fewer times than its reference routine calls
//   SIGN/DSIGN (data/fortran-sign-calls.json, from bin/gen-fortran-sign-calls.mjs).
//   This is what catches the ternary forms: a `b >= 0 ? a : -a` can be a faithful
//   `IF ( B.GE.ZERO )`, so the rule cannot reject the shape, only the count.

var path = require( 'path' );

var COUNTS = require( path.join( __dirname, '..', '..', '..', 'data', 'fortran-sign-calls.json' ) );

// Translations that write two reference branches as one loop, and so one SIGN
// call for two: the count they must reach. The reference repeats each loop for
// INCX = 1 and INCX != 1; the JS walks x with a stride either way.
var MERGED = {
	dla_geamv: 2,
	dla_syamv: 2,
	zla_gbamv: 2,
	zla_geamv: 2,
	zla_heamv: 2,
	zla_syamv: 2
};

var MODULE_FILE = /(^|\/)lib\/(blas|lapack|arpack)\/([^/]+)\/lib\/([^/]+)\.js$/;
var LOCAL_NAME = /^(sign|dsign|fsign|copysign)$/i;

var rule = {
	'meta': {
		'docs': {
			'description': 'require Fortran SIGN( A, B ) to be translated with `copysign` from lib/util.js'
		},
		'messages': {
			'mathSign': '`Math.sign` takes -0 as 0 and 0 as neither sign. Translate Fortran SIGN( A, B ) with `copysign( A, B )` from lib/util.js, which follows the sign bit of B as gfortran does (ticket 0153).',
			'localSign': 'Local `{{name}}`: translate Fortran SIGN( A, B ) with `copysign( A, B )` from lib/util.js, the one implementation of gfortran\'s SIGN (ticket 0153).',
			'count': 'The reference {{routine}} calls SIGN/DSIGN {{expected}} time(s); this file calls `copysign` {{actual}} time(s). Translate each SIGN( A, B ) as `copysign( A, B )` from lib/util.js: hand-written forms such as `b >= 0 ? a : -a` take -0 as positive (ticket 0153).'
		},
		'schema': [],
		'type': 'problem'
	},
	'create': function main( context ) {
		var filename = ( context.filename || context.getFilename() ).replace( /\\/g, '/' );
		var m = MODULE_FILE.exec( filename );
		var routine;
		var expected;
		var calls = 0;

		if ( !m ) {
			return {};
		}
		routine = m[ 3 ];
		expected = ( m[ 4 ] === 'base' && Object.prototype.hasOwnProperty.call( COUNTS, routine ) ) ? COUNTS[ routine ] : 0;
		if ( expected > 0 && Object.prototype.hasOwnProperty.call( MERGED, routine ) ) {
			expected = MERGED[ routine ];
		}

		function reportLocal( node, name ) {
			context.report({
				'node': node,
				'messageId': 'localSign',
				'data': {
					'name': name
				}
			});
		}

		return {
			'CallExpression': function check( node ) {
				var c = node.callee;
				if ( c.type === 'Identifier' && c.name === 'copysign' ) {
					calls += 1;
					return;
				}
				if ( c.type === 'MemberExpression' && !c.computed && c.object.type === 'Identifier' && c.object.name === 'Math' && c.property.name === 'sign' ) {
					context.report({
						'node': node,
						'messageId': 'mathSign'
					});
				}
			},
			'FunctionDeclaration': function check( node ) {
				if ( node.id && LOCAL_NAME.test( node.id.name ) ) {
					reportLocal( node, node.id.name );
				}
			},
			'VariableDeclarator': function check( node ) {
				if ( node.id.type === 'Identifier' && LOCAL_NAME.test( node.id.name ) && node.init && ( node.init.type === 'FunctionExpression' || node.init.type === 'ArrowFunctionExpression' ) ) {
					reportLocal( node, node.id.name );
				}
			},
			'Program:exit': function check( node ) {
				if ( calls < expected ) {
					context.report({
						'node': node,
						'messageId': 'count',
						'data': {
							'routine': routine.toUpperCase(),
							'expected': String( expected ),
							'actual': String( calls )
						}
					});
				}
			}
		};
	}
};

module.exports = rule;
