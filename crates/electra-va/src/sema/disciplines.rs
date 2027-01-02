use super::*;
#[derive(Clone, Debug)]
pub(crate) struct DisciplineTable {
    /// Map from discipline name -> `DisciplineKind`.
    disciplines: HashMap<String, DisciplineKind>,
    /// Map from nature name -> access function identifier (e.g., `"Voltage"` -> `"V"`).
    nature_access: HashMap<String, String>,
    /// Map from potential accessor name -> `DisciplineKind`.
    potential_accessors: HashMap<String, DisciplineKind>,
    /// Map from flow accessor name -> `DisciplineKind`.
    flow_accessors: HashMap<String, DisciplineKind>,
}

impl DisciplineTable {
    pub(crate) fn with_builtins() -> Self {
        let mut disciplines = HashMap::new();
        disciplines.insert("electrical".to_owned(), DisciplineKind::Electrical);
        disciplines.insert("voltage".to_owned(), DisciplineKind::Electrical);
        disciplines.insert("current".to_owned(), DisciplineKind::Electrical);
        disciplines.insert("thermal".to_owned(), DisciplineKind::Thermal);

        let mut nature_access = HashMap::new();
        nature_access.insert("Voltage".to_owned(), "V".to_owned());
        nature_access.insert("Current".to_owned(), "I".to_owned());
        nature_access.insert("Temperature".to_owned(), "Temp".to_owned());
        nature_access.insert("Power".to_owned(), "Pwr".to_owned());

        let mut potential_accessors = HashMap::new();
        potential_accessors.insert("V".to_owned(), DisciplineKind::Electrical);
        potential_accessors.insert("Temp".to_owned(), DisciplineKind::Thermal);

        let mut flow_accessors = HashMap::new();
        flow_accessors.insert("I".to_owned(), DisciplineKind::Electrical);
        flow_accessors.insert("Pwr".to_owned(), DisciplineKind::Thermal);

        Self {
            disciplines,
            nature_access,
            potential_accessors,
            flow_accessors,
        }
    }

    pub(super) fn register_nature(&mut self, decl: &crate::ast::NatureDecl) {
        for (k, v) in &decl.attributes {
            if k == "access"
                && let ExprKind::Ident(acc) = &v.kind
            {
                self.nature_access.insert(decl.name.clone(), acc.clone());
            }
        }
    }

    pub(super) fn register_discipline(&mut self, decl: &crate::ast::DisciplineDecl) {
        let kind = if decl.name.eq_ignore_ascii_case("thermal")
            || decl
                .potential
                .as_deref()
                .is_some_and(|p| p.eq_ignore_ascii_case("Temperature"))
            || decl
                .flow
                .as_deref()
                .is_some_and(|f| f.eq_ignore_ascii_case("Power"))
        {
            DisciplineKind::Thermal
        } else {
            DisciplineKind::Electrical
        };
        self.disciplines.insert(decl.name.clone(), kind);
        if let Some(pot) = &decl.potential
            && let Some(acc) = self.nature_access.get(pot)
        {
            self.potential_accessors.insert(acc.clone(), kind);
        }
        if let Some(flw) = &decl.flow
            && let Some(acc) = self.nature_access.get(flw)
        {
            self.flow_accessors.insert(acc.clone(), kind);
        }
    }

    pub(crate) fn lookup_discipline(&self, name: &str) -> Option<DisciplineKind> {
        self.disciplines.get(name).copied()
    }

    pub(crate) fn potential_kind(&self, acc: &str) -> Option<DisciplineKind> {
        self.potential_accessors.get(acc).copied()
    }

    pub(crate) fn flow_kind(&self, acc: &str) -> Option<DisciplineKind> {
        self.flow_accessors.get(acc).copied()
    }
}
