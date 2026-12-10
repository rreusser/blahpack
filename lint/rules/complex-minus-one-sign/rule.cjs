'use strict';

// Require a complex minus one written as (-1, +0) to say which reference form
// it translates (ticket 0148).
//
// The reference's `-CONE` (and `-ONE` of a complex ONE = (1, 0)) negates both
// parts, giving (-1, -0). `new Complex128( -1.0, 0.0 )` is (-1, +0), and exact
// zeros computed from it then carry the other sign (ticket 0147 fixed 70
// modules). (-1, +0) is right only where the reference itself writes it:
// `DCMPLX( -ONE, ZERO )`, a PARAMETER `(-1.0D+0, 0.0D+0)`, or a real -1
// converted to complex. Such a site carries a comment on the same line, or the
// line above, naming the reference form and containing the word `reference`;
// every other one should be `new Complex128( -1.0, -0.0 )`.
//
// The rule also reads the constants `ONE`/`CONE` as 1 and `ZERO`/`CZERO` as 0
// (`new Complex128( -ONE, ZERO )`), and the split form, where consecutive
// statements assign the real and imaginary parts of one value (`ajjR = -1.0;
// ajjI = 0.0;`): ztrti2, ztptri and zlatdf wrote AJJ = -ONE and -CONE that
// way (ticket 0152).

function isNumber( node, value ) {
	return node.type === 'Literal' && node.value === value;
}

function isOne( node ) {
	return isNumber( node, 1 ) || ( node.type === 'Identifier' && /^C?ONE$/.test( node.name ) );
}

function isMinusOne( node ) {
	return node.type === 'UnaryExpression' && node.operator === '-' && isOne( node.argument );
}

function isPositiveZero( node ) {
	if ( node.type === 'UnaryExpression' && node.operator === '+' ) {
		node = node.argument;
	}
	return isNumber( node, 0 ) || ( node.type === 'Identifier' && /^C?ZERO$/.test( node.name ) );
}

// Returns the assignment `name = value` of an expression statement, or null.
function assignment( stmt ) {
	var e;
	if ( !stmt || stmt.type !== 'ExpressionStatement' ) {
		return null;
	}
	e = stmt.expression;
	if ( e.type !== 'AssignmentExpression' || e.operator !== '=' || e.left.type !== 'Identifier' ) {
		return null;
	}
	return e;
}

// Whether two names are the real and imaginary parts of one value: `ajjR`/`ajjI`, `pmr`/`pmi`.
function isPair( re, im ) {
	if ( re.length < 2 || re.length !== im.length || re.slice( 0, -1 ) !== im.slice( 0, -1 ) ) {
		return false;
	}
	return ( re.slice( -1 ) === 'R' && im.slice( -1 ) === 'I' ) || ( re.slice( -1 ) === 'r' && im.slice( -1 ) === 'i' );
}

var rule = {
	'meta': {
		'docs': {
			'description': 'require `new Complex128( -1, +0 )` to cite the reference form it translates'
		},
		'messages': {
			'splitPositiveZero': 'These two statements set a complex value to (-1, +0), but the reference\'s `-CONE` (or `-ONE` of a complex ONE) is (-1, -0) (ticket 0147). Write the imaginary part as `-0.0`, or, where the reference itself writes (-1, +0), say so in a comment on these lines or the line above that contains the word `reference`.',
			'positiveZero': '`new Complex128( -1.0, 0.0 )` is (-1, +0), but the reference\'s `-CONE` is (-1, -0) (ticket 0147). Write `new Complex128( -1.0, -0.0 )`, or, where the reference itself writes (-1, +0) (`DCMPLX( -ONE, ZERO )`, a `(-1.0D+0, 0.0D+0)` PARAMETER, a real -1), say so in a comment on this line or the line above that contains the word `reference`.'
		},
		'schema': [],
		'type': 'problem'
	},
	'create': function main( context ) {
		var sourceCode = context.sourceCode || context.getSourceCode();

		function cited( node ) {
			var line = node.loc.start.line;
			return sourceCode.getAllComments().some( function some( c ) {
				return ( c.loc.end.line === line || c.loc.end.line === line - 1 || c.loc.start.line === node.loc.end.line ) && /reference/i.test( c.value );
			});
		}

		function checkBody( body ) {
			var re;
			var im;
			var i;
			for ( i = 0; i + 1 < body.length; i++ ) {
				re = assignment( body[ i ] );
				im = assignment( body[ i + 1 ] );
				if ( !re || !im || !isPair( re.left.name, im.left.name ) ) {
					continue;
				}
				if ( !isMinusOne( re.right ) || !isPositiveZero( im.right ) ) {
					continue;
				}
				if ( cited( body[ i ] ) || cited( body[ i + 1 ] ) ) {
					continue;
				}
				context.report({
					'node': body[ i ],
					'messageId': 'splitPositiveZero'
				});
			}
		}

		return {
			'BlockStatement': function onBlock( node ) {
				checkBody( node.body );
			},
			'Program': function onProgram( node ) {
				checkBody( node.body );
			},
			'SwitchCase': function onCase( node ) {
				checkBody( node.consequent );
			},
			'NewExpression': function onNew( node ) {
				var args = node.arguments;
				if ( node.callee.type !== 'Identifier' || node.callee.name !== 'Complex128' || args.length !== 2 ) {
					return;
				}
				if ( !isMinusOne( args[ 0 ] ) || !isPositiveZero( args[ 1 ] ) ) {
					return;
				}
				if ( cited( node ) ) {
					return;
				}
				context.report({
					'node': node,
					'messageId': 'positiveZero'
				});
			}
		};
	}
};

module.exports = rule;
