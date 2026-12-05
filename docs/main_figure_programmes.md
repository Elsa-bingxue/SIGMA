# Original programme workflow and figure reproduction

SIGMA separates fitting the interface field, selecting candidate ions, grouping
their distance profiles, and evaluating a fixed programme in another region.

`discover_programs` bins each candidate ion along signed distance, normalizes the
valid profile and uses Ward clustering. `selection_mode="reference"` preserves
the supplied final candidate order. `selection_mode="lambda_profile"` retains
the original lambda-ranking and bin-edge convention. Programme labels are local
to the input, coordinate and candidate table; P0 in two sections is not the same
molecular set unless the member table is explicitly shared.

For the main-figure comparisons, keep the saved P memberships and their recorded
intensity scaling when changing the distance readout or transferring a programme.
Loading an existing fitted field does not require retraining:

```python
from sigma_spatial import update_interface_coordinate, run_reference_analysis

continuous = update_interface_coordinate(fitted_adata, copy=True)
analysis = run_reference_analysis(
    continuous, dataset="HBC515",
    ranking_path="BC515_final_ranking.csv",
    assignments_path="BC515_metabolic_program_assignments.csv",
    output_dir="programme_results",
)
```

The tables must match the input feature order and analysis. Confirm the saved
programme identifiers before selecting a leading programme. Recalculate profile
and near/far summaries for a new coordinate while preserving the member table;
do not relabel a fresh clustering as the original programme.

The current manuscript combines frozen fitted fields and memberships with
subsequent continuous-distance readouts and independent comparator fits. Its
figure source index records those inputs. Installing a newer package does not
change their historical software provenance. The old `reproduce-manuscript`
command uses historical manuscript-v1 numbering and is not the current six-figure
build entry point. Raw study data and fitted objects are distributed separately.
