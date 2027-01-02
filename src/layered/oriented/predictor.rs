//! Analytical transport between two layouts at a fixed combination and branch.
use super::{
    super::{profile as pr, solver, Forces},
    OrientedSection, Section, Stage, State,
};
use std::{cell::OnceCell, rc::Rc};

pub(super) struct Seed {
    pub(super) q: State,
    pub(super) base: Option<Rc<OrientedSection>>,
    pub(super) jacobian: OnceCell<[[f64; 6]; 6]>,
}

impl Seed {
    pub(super) fn start(
        &self,
        next: &Section,
        target: Forces,
        stage: Stage,
    ) -> (State, Option<Forces>, bool) {
        let Some(old) = &self.base else {
            return (self.q, None, false);
        };
        pr::bump(pr::Prediction);
        let _time = pr::span(pr::PredictionNs);
        let j = self.jacobian.get_or_init(|| {
            pr::bump(pr::Matrices);
            old.core.predictor_matrix(self.q, stage)
        });
        let m = next.material(stage);
        let f = next.response(self.q, m);
        // F_new - R(q_old,A_new) = dF - J_A dA + residual_old.
        // At fixed q each physical bar contributes linearly in its own area.
        // Using the actual layout includes entering/leaving a second row and
        // changes to the wall demand, with no division by the group increment.
        let error = |y: Forces| std::array::from_fn(|i| target[i] - y[i]);
        let rhs = error(f);
        if let Some(step) = solver::linear(*j, rhs) {
            let trial = std::array::from_fn(|i| self.q[i] + step[i]);
            if solver::norm(trial) <= 200. {
                let y = next.response(trial, m);
                if solver::norm(error(y)) < solver::norm(rhs) {
                    pr::bump(pr::Predicted);
                    return (trial, Some(y), true);
                }
                pr::bump(pr::NoImprovement);
                return (self.q, Some(f), false);
            }
        }
        pr::bump(pr::BadMatrix);
        (self.q, Some(f), false)
    }
}
