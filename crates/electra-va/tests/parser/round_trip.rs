use super::*;
/// Zero out all spans recursively so two ASTs can be compared structurally after format/re-parse.
fn strip_spans(file: &mut SourceFile) {
    let z = Span::default();
    for item in &mut file.items {
        match item {
            TopItem::Nature(n) => {
                n.span = z;
                for (_, e) in &mut n.attributes {
                    strip_expr_spans(e);
                }
            }
            TopItem::Discipline(d) => d.span = z,
            TopItem::Module(m) => strip_module_spans(m),
        }
    }
}

fn strip_module_spans(m: &mut ModuleDecl) {
    let z = Span::default();
    m.span = z;
    for a in &mut m.attributes {
        a.span = z;
        if let Some(v) = &mut a.value {
            strip_expr_spans(v);
        }
    }
    for p in &mut m.port_decls {
        p.span = z;
    }
    for n in &mut m.nets {
        n.span = z;
    }
    for b in &mut m.branches {
        b.span = z;
    }
    for p in &mut m.params {
        p.span = z;
        for a in &mut p.attributes {
            a.span = z;
            if let Some(v) = &mut a.value {
                strip_expr_spans(v);
            }
        }
        strip_expr_spans(&mut p.default);
        for bd in &mut p.bounds {
            bd.span = z;
            if let electra_va::ast::RangeEndpoint::Finite(e) = &mut bd.lower {
                strip_expr_spans(e);
            }
            if let electra_va::ast::RangeEndpoint::Finite(e) = &mut bd.upper {
                strip_expr_spans(e);
            }
        }
    }
    for a in &mut m.aliases {
        a.span = z;
    }
    for v in &mut m.vars {
        strip_var_spans(v);
    }
    for f in &mut m.functions {
        f.span = z;
        for p in &mut f.params {
            p.span = z;
        }
        for v in &mut f.vars {
            strip_var_spans(v);
        }
        strip_stmt_spans(&mut f.body);
    }
    for s in &mut m.analog_blocks {
        strip_stmt_spans(s);
    }
}

fn strip_var_spans(v: &mut electra_va::ast::VarDecl) {
    let z = Span::default();
    v.span = z;
    for a in &mut v.attributes {
        a.span = z;
        if let Some(val) = &mut a.value {
            strip_expr_spans(val);
        }
    }
    for d in &mut v.decls {
        d.span = z;
        if let Some(e) = &mut d.init {
            strip_expr_spans(e);
        }
    }
}

fn strip_stmt_spans(stmt: &mut Stmt) {
    let z = Span::default();
    match stmt {
        Stmt::Block {
            vars, stmts, span, ..
        } => {
            *span = z;
            for v in vars {
                strip_var_spans(v);
            }
            for s in stmts {
                strip_stmt_spans(s);
            }
        }
        Stmt::Assign { value, span, .. } | Stmt::Contribute { value, span, .. } => {
            *span = z;
            strip_expr_spans(value);
        }
        Stmt::If {
            cond,
            then_branch,
            else_branch,
            span,
        } => {
            *span = z;
            strip_expr_spans(cond);
            strip_stmt_spans(then_branch);
            if let Some(eb) = else_branch {
                strip_stmt_spans(eb);
            }
        }
        Stmt::While { cond, body, span } => {
            *span = z;
            strip_expr_spans(cond);
            strip_stmt_spans(body);
        }
        Stmt::For {
            init,
            cond,
            step,
            body,
            span,
        } => {
            *span = z;
            if let Some(i) = init {
                strip_stmt_spans(i);
            }
            if let Some(c) = cond {
                strip_expr_spans(c);
            }
            if let Some(s) = step {
                strip_stmt_spans(s);
            }
            strip_stmt_spans(body);
        }
        Stmt::Case {
            expr,
            arms,
            default,
            span,
        } => {
            *span = z;
            strip_expr_spans(expr);
            for (pats, body) in arms {
                for p in pats {
                    strip_expr_spans(p);
                }
                strip_stmt_spans(body);
            }
            if let Some(d) = default {
                strip_stmt_spans(d);
            }
        }
        Stmt::ExprStmt { expr, span } => {
            *span = z;
            strip_expr_spans(expr);
        }
        Stmt::Empty { span } => *span = z,
    }
}

fn strip_expr_spans(expr: &mut Expr) {
    expr.span = Span::default();
    match &mut expr.kind {
        ExprKind::Unary { expr: inner, .. } => strip_expr_spans(inner),
        ExprKind::Binary { lhs, rhs, .. } => {
            strip_expr_spans(lhs);
            strip_expr_spans(rhs);
        }
        ExprKind::Ternary {
            cond,
            then_expr,
            else_expr,
        } => {
            strip_expr_spans(cond);
            strip_expr_spans(then_expr);
            strip_expr_spans(else_expr);
        }
        ExprKind::Call { args, .. } | ExprKind::SysCall { args, .. } => {
            for a in args {
                strip_expr_spans(a);
            }
        }
        _ => {}
    }
}

pub(super) fn assert_round_trip(name: &str, mut ast1: SourceFile) {
    let formatted = format_source_file(&ast1);
    let mut ast2 = parse_str(&formatted)
        .unwrap_or_else(|e| panic!("round-trip re-parse failed for {name}: {e}\n{formatted}"));
    strip_spans(&mut ast1);
    strip_spans(&mut ast2);
    assert_eq!(ast1, ast2, "round-trip AST mismatch for {name}");
}
