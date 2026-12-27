//! Сравнение для симметричных панелей при Nx = Ny = p τ h, Nxy = τ h.
//! Источники и пределы применимости см. в oracle/README.md.
use rconcrete_rc_shell::{ndm::Section, BarRow, Demand, Forces, Settings, Shell, WoodRule};

// Статическая модель в плоскости. В обоих направлениях одинаковое
// напряжение арматуры. Допустимые главные напряжения бетона [-fc,0].
fn membrane_limit(p: f64, rho: f64, fy: f64, fc: f64) -> f64 {
    // Суммарный вклад арматуры S лежит в [-rho*fy, rho*fy].
    // При заданном τ бетон требует (p+1)τ <= S <= fc+(p-1)τ.
    (0.5 * fc)
        .min(rho * fy / (1. + p))
        .min((fc + rho * fy) / (1. - p))
}

fn boundary(mut feasible: impl FnMut(f64) -> bool) -> f64 {
    let (mut l, mut r) = (0., 40.);
    assert!(feasible(l) && !feasible(r));
    for _ in 0..22 {
        let q = (l + r) * 0.5;
        if feasible(q) {
            l = q;
        } else {
            r = q;
        }
    }
    l
}

#[test]
fn coupled_membrane_against_fixed_layout_check() {
    // B35, A500. Погонная сила взята для толщины 200 мм.
    let shell = Shell::plate(
        200.,
        Settings {
            concrete: 4,
            steel: 0,
            asbx: 30.,
            asby: 40.,
            astx: 30.,
            asty: 40.,
            ..Default::default()
        },
    );
    for rho in [0.005, 0.01, 0.0179] {
        let a = [rho * 1000.; 4];
        for p in [-0.69, -0.39, 0., 0.32] {
            let coupled = membrane_limit(p, rho, 435., 19.5);
            let load = |q| Demand {
                id: 1,
                design: Forces {
                    n: [p * q * 200., p * q * 200., q * 200.],
                    m: [0.; 3],
                },
                design_long: Forces::default(),
                normative: Forces::default(),
                normative_long: Forces::default(),
            };
            // Измеряем старую границу отдельных полос и полную проверку раздельно.
            let strip = boundary(|q| {
                shell
                    .check(&[load(q)], a)
                    .unwrap()
                    .strength_failure
                    .is_none()
            });
            let checked = boundary(|q| shell.check(&[load(q)], a).unwrap().passed());
            assert!((checked - coupled).abs() < 2e-5);
            let rows = std::array::from_fn(|i| {
                vec![BarRow {
                    cover_mm: if i < 2 { 30. } else { 40. },
                    area_cm2: a[i],
                    diameter_mm: None,
                }]
            });
            let wood = boundary(|q| {
                shell
                    .wood_limit(&[load(q)], &rows, WoodRule::Variable)
                    .unwrap()
                    .is_none_or(|v| v.passed())
            });
            let exact = (rho * 435. / (1. + p)).min(((1. - rho) * 19.5 + rho * 400.) / (1. - p));
            assert!((strip - exact).abs() < 2e-5);
            assert!((wood - exact).abs() < 2e-5);
            if strip > coupled + 0.01 {
                let d = load((strip + coupled) / 2.);
                println!(
                    "Между границами rho={rho} p={p} проверка с пределом бетона={} WoodK={} Combined={:?}",
                    shell.check(&[d], a).unwrap().passed(),
                    shell
                        .wood_limit(&[d], &rows, WoodRule::Variable)
                        .unwrap()
                        .unwrap()
                        .passed(),
                    shell.design(&[d]).map(|v| v.areas)
                );
            }
            println!("B35 rho={rho} p={p} coupled={coupled:.4} KM={strip:.4} WoodK={wood:.4}");
            if (rho * 435. / (1. + p)) < 19.5 / 2. {
                assert!((strip - coupled).abs() < 2e-5);
            } else {
                // На этой ветви сжатие бетона в двумерной модели ограничивает
                // сдвиг отдельно. Результат полос не считаем эталоном.
                assert!(strip > coupled);
            }
        }
    }
}

#[test]
fn toronto_panels_diagnostic() {
    // Вне таблиц классов. Подстановка измеренных fc и fy только для
    // сравнения диагональных полос с экспериментом, без подбора и SLS.
    let h = 70.;
    let rho = 0.0179;
    for (name, p, fc, fy, test) in [
        ("PV27", 0., 20.5, 442., 6.35),
        ("PV23", -0.39, 20.5, 518., 8.87),
        ("PV25", -0.69, 19.2, 466., 9.12),
        ("PV28", 0.32, 19., 483., 5.80),
    ] {
        let sec = Section {
            h,
            ab: 15.,
            at: 15.,
            rb: fc,
            rt: 0.,
            eb: 30000.,
            rs: fy,
            rsc: fy,
        };
        let coupled = membrane_limit(p, rho, fy, fc);
        let strip = boundary(|q| {
            [p + 1., p - 1.].into_iter().all(|factor| {
                sec.equilibrium([factor * q * h, 0.], [rho * h * 5.; 2], false, None)
                    .is_some()
            })
        });
        // Проверка решения НДМ относительно двух осевых пределов.
        let exact = (rho * fy / (1. + p)).min(((1. - rho) * fc + rho * fy.min(400.)) / (1. - p));
        assert!((strip - exact).abs() < 2e-5);
        println!(
            "{name} exp={test:.2} coupled={coupled:.4} NDM={strip:.4} delta={:.1}%",
            100. * (strip / test - 1.)
        );
    }
}
