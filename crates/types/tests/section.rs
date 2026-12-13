use fem_types::{ElemId, SectionAssignment, SectionAssignmentError, SectionId};

#[test]
fn uniform_assignment_returns_the_same_section_for_every_element() {
    let assignment = SectionAssignment::Uniform(SectionId(2));

    assert!(assignment.is_uniform());
    for index in [0, 1, 100] {
        assert_eq!(assignment.get(ElemId(index)), Some(SectionId(2)));
    }
    assert_eq!(assignment.entry_count(), 1);
    assignment.validate(3, 3).unwrap();
}

#[test]
fn per_element_assignment_requires_one_entry_per_element() {
    let assignment = SectionAssignment::PerElement(vec![SectionId(0), SectionId(1), SectionId(0)]);

    assert!(!assignment.is_uniform());
    assert_eq!(assignment.entry_count(), 3);
    assert_eq!(assignment.get(ElemId(1)), Some(SectionId(1)));
    assert_eq!(assignment.get(ElemId(3)), None);
    assignment.validate(3, 2).unwrap();

    assert_eq!(
        assignment.validate(2, 2).unwrap_err(),
        SectionAssignmentError::Length {
            expected: 2,
            found: 3,
        }
    );
}

#[test]
fn rejects_unknown_section_ids() {
    assert_eq!(
        SectionAssignment::Uniform(SectionId(1))
            .validate(1, 1)
            .unwrap_err(),
        SectionAssignmentError::UnknownSection {
            element: None,
            section: SectionId(1),
        }
    );

    assert_eq!(
        SectionAssignment::PerElement(vec![SectionId(0), SectionId(2)])
            .validate(2, 2)
            .unwrap_err(),
        SectionAssignmentError::UnknownSection {
            element: Some(1),
            section: SectionId(2),
        }
    );
}

#[test]
fn assignment_expands_lazily_and_compacts_again() {
    let mut assignment = SectionAssignment::Uniform(SectionId(0));

    // Assigning the same section keeps the uniform representation.
    assignment.set(ElemId(1), SectionId(0), 3);
    assert!(assignment.is_uniform());

    assignment.set(ElemId(1), SectionId(1), 3);
    assert_eq!(
        assignment,
        SectionAssignment::PerElement(vec![SectionId(0), SectionId(1), SectionId(0)])
    );

    assignment.set(ElemId(0), SectionId(1), 3);
    assignment.set(ElemId(2), SectionId(1), 3);
    assignment.compact();
    assert_eq!(assignment, SectionAssignment::Uniform(SectionId(1)));

    assignment.set_all(SectionId(0));
    assert_eq!(assignment, SectionAssignment::Uniform(SectionId(0)));
}
