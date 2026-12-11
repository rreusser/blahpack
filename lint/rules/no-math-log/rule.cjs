'use strict';

// Disallow `Math.log` (and stdlib's `ln`) in module code.
//
// Fortran's LOG of a double precision value is libm's `log`. V8's `Math.log`
// is not correctly rounded: it differs from gfortran's LOG in the last bit for
// about 2% of arguments, including log(3) and 1,934 of the integers up to
// 200,000, so tolerances and iteration counts derived from a logarithm (dlarre's
// RTOL = LOG(DBLE(IN))*4*EPS) drift from the reference (ticket 0172). Use
// `log( x )` from lib/util.js, which is correctly rounded and agrees with
// gfortran's LOG on every integer up to 9,169 and all but 317 of two million
// arguments (the near ties where libm itself is not correctly rounded).
// Aliasing it (`const ln = Math.log`) is caught too, as is importing stdlib's
// `ln`, which is not libm's either.

var rule = {
	'meta': {
		'docs': {
			'description': 'disallow `Math.log` and stdlib `ln` in module code; use `log` from lib/util.js'
		},
		'messages': {
			'mathLog': '`Math.log` differs from the reference\'s LOG (libm `log`) in the last bit for about 2% of arguments, including log( 3 ) (ticket 0172). Use `log( x )` from lib/util.js, which is correctly rounded.',
			'stdlibLn': '`@stdlib/math/base/special/ln` is not the reference\'s LOG (libm `log`) and can differ from it in the last bit (ticket 0172). Use `log( x )` from lib/util.js, which is correctly rounded.'
		},
		'schema': [],
		'type': 'problem'
	},
	'create': function main( context ) {
		return {
			'MemberExpression': function member( node ) {
				var prop;
				if ( node.object.type !== 'Identifier' || node.object.name !== 'Math' ) {
					return;
				}
				prop = node.property;
				if ( ( !node.computed && prop.type === 'Identifier' && prop.name === 'log' ) || ( node.computed && prop.type === 'Literal' && prop.value === 'log' ) ) {
					context.report({
						'node': node,
						'messageId': 'mathLog'
					});
				}
			},
			'ImportDeclaration': function imp( node ) {
				if ( /^@stdlib\/math\/base\/special\/ln(\/lib(\/index\.js)?)?$/.test( node.source.value ) ) {
					context.report({
						'node': node,
						'messageId': 'stdlibLn'
					});
				}
			}
		};
	}
};

module.exports = rule;
