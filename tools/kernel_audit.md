# Kernelization audit of src/Writer.jl

Made by `tools/kernel_audit.py`. The group is a first proposal from text checks. The user picks the targets of step 6.

The source has 56 computing kernels and 182 other functions with 4601 lines.

| Group | Functions | Lines | Share of run time (inclusive) |
|---|---|---|---|
| A | 1 | 16 | largest: 0.0 % |
| B | 34 | 895 | largest: 10.7 % |
| C | 59 | 2162 | largest: 15.0 % |
| - | 88 | 1528 | largest: 74.9 % |

Group A: loops that read and write by index. Group B: a kernel after a change of structure. Group C: sequential by nature. `-`: no candidate (no loop, or text and file output).

Violation codes: alloc = allocation or comprehension, bcast = broadcast, call = call outside the skill-stade list, idx = inline `a[b[i]]`, kw = keyword argument, ifelse, idiv = integer division or compound operator, bool = stored comparison or Bool literal, nest = unfused nest, kcall = call of a kernel.
Properties: F = number of `for` loops, W = number of `while` loops, R = recursion, D = uses Dict, Set or NamedTuple, P = push! or similar, S = sort, K = a scalar carries a value in a loop, IO = text or file output.
`deriv` marks a function on the path from the mesh parameters to the coordinates of a structured mesh.

## The 15 largest shares of run time

| Function | Share (inclusive) | Group | Proposed kernel |
|---|---|---|---|
| `_write_level` | 74.9 % | - |  |
| `write_hdf5` | 62.1 % | - |  |
| `_write_ds` | 18.7 % | - |  |
| `_build_tetra` | 15.0 % | C | build_tetra_test_kernel (batch of tests) |
| `_triangulate_domain3` | 15.0 % | C | triangulate_domain3_test_kernel (batch of tests) |
| `_dry3!` | 11.2 % | - |  |
| `_build_edge_registry` | 10.7 % | B | build_edge_registry_count_kernel, build_edge_registry_fill_kernel |
| `_cavity3!` | 9.7 % | C | cavity3!_test_kernel (batch of tests) |
| `_insphere_cell3` | 9.1 % | C | insphere_cell3_test_kernel (batch of tests) |
| `_insphere_exact` | 8.8 % | - |  |
| `_exp_mul` | 7.6 % | B | exp_mul_count_kernel, exp_mul_fill_kernel |
| `_insert3!` | 7.4 % | - |  |
| `_exp_sum` | 6.8 % | B | exp_sum_count_kernel, exp_sum_fill_kernel |
| `_exp_grow` | 6.6 % | B | exp_grow_count_kernel, exp_grow_fill_kernel |
| `_build_triangle` | 5.2 % | C | build_triangle_test_kernel (batch of tests) |

## Group A: rewrite as a kernel (1)

| Function | Lines | N | Section | Violations | Properties | Share | deriv | Proposed kernel |
|---|---|---|---|---|---|---|---|---|
| `_obstacle_capture` | 7200-7215 | 16 | builders, config check, periodicity: Hierarchy: nested refinement | call 2 | F1 K | 0.0 % |  | obstacle_capture_kernel |

## Group B: split into kernels and a thin driver (34)

| Function | Lines | N | Section | Violations | Properties | Share | deriv | Proposed kernel |
|---|---|---|---|---|---|---|---|---|
| `_build_edge_registry` | 2831-2873 | 43 | shared driver code: Edges, cell-to-edge, vertex-to-cell | alloc 2, bool 2, call 10, idx 1, nest 1 | F6 P S K | 10.7 % | yes | build_edge_registry_count_kernel, build_edge_registry_fill_kernel |
| `_exp_mul` | 2574-2580 | 7 | shared driver code: Exact predicates | call 2 | F1 | 7.6 % |  | exp_mul_count_kernel, exp_mul_fill_kernel |
| `_exp_sum` | 2548-2554 | 7 | shared driver code: Exact predicates | call 1 | F1 | 6.8 % |  | exp_sum_count_kernel, exp_sum_fill_kernel |
| `_exp_grow` | 2536-2545 | 10 | shared driver code: Exact predicates | call 4 | F1 P | 6.6 % |  | exp_grow_count_kernel, exp_grow_fill_kernel |
| `_build_equilateral` | 6726-6778 | 53 | builders, config check, periodicity: Builders | alloc 1, call 24, idx 1, kcall 7 | F2 D | 4.6 % | yes | build_equilateral_count_kernel, build_equilateral_fill_kernel |
| `_exp_scale` | 2557-2571 | 15 | shared driver code: Exact predicates | call 11 | F1 P | 2.5 % |  | exp_scale_count_kernel, exp_scale_fill_kernel |
| `_process_cell2!` | 3531-3550 | 20 | 2-D mesher core: Bad cells | bool 1, call 10 | F1 D S | 2.3 % |  | process_cell2!_count_kernel, process_cell2!_fill_kernel |
| `_process_cell3!` | 5662-5684 | 23 | 3-D mesher core: Splitting cells | bool 1, call 14 | F2 D S | 1.6 % |  | process_cell3!_count_kernel, process_cell3!_fill_kernel |
| `_edge_markers_grid_2d` | 6502-6524 | 23 | builders, config check, periodicity: Helpers of the structured builders | alloc 1, call 5 | F1 | 0.8 % |  | edge_markers_grid_2d_count_kernel, edge_markers_grid_2d_fill_kernel |
| `_vertex_to_cell` | 2878-2895 | 18 | shared driver code: Edges, cell-to-edge, vertex-to-cell | alloc 3, call 7, idx 1 | F3 | 0.7 % |  | vertex_to_cell_count_kernel, vertex_to_cell_fill_kernel |
| `_flip_pass3` | 6126-6271 | 146 | 3-D mesher core: The 3-D mesh builder | alloc 7, bool 4, call 62, idx 1, kcall 7 | F12 P S K | 0.4 % |  | flip_pass3_count_kernel, flip_pass3_fill_kernel |
| `_find_face3` | 4358-4377 | 20 | 3-D mesher core: Point location | call 1 | F3 D | 0.3 % |  | find_face3_count_kernel, find_face3_fill_kernel |
| `_split_segment_apply3!` | 5481-5510 | 30 | 3-D mesher core: Splitting segments | call 17 | F1 D | 0.1 % |  | split_segment_apply3!_count_kernel, split_segment_apply3!_fill_kernel |
| `_find_edge3` | 4346-4354 | 9 | 3-D mesher core: Point location | call 1, nest 1 | F2 D | 0.1 % |  | find_edge3_count_kernel, find_edge3_fill_kernel |
| `_slot_of2` | 3056-3061 | 6 | 2-D mesher core: The mesher state | call 1 | F1 D | 0.1 % |  | slot_of2_count_kernel, slot_of2_fill_kernel |
| `_slot_of3` | 4236-4241 | 6 | 3-D mesher core: The mesher state | call 1 | F1 D | 0.0 % |  | slot_of3_count_kernel, slot_of3_fill_kernel |
| `_edge_ring3` | 6052-6085 | 34 | 3-D mesher core: The 3-D mesh builder | call 1 | F4 P | 0.0 % |  | edge_ring3_count_kernel, edge_ring3_fill_kernel |
| `_link_subfacets3!` | 4977-5000 | 24 | 3-D mesher core: The facet layer | bool 2, call 2 | F3 D | 0.0 % |  | link_subfacets3!_count_kernel, link_subfacets3!_fill_kernel |
| `_mark_halves2!` | 3430-3449 | 20 | 2-D mesher core: Segments | bool 6 | F1 D |  |  | mark_halves2!_count_kernel, mark_halves2!_fill_kernel |
| `_start_bounding_tetra3!` | 4655-4673 | 19 | 3-D mesher core: Insertion of one vertex (Bowyer-Watson) | call 6 | F1 D |  |  | start_bounding_tetra3!_count_kernel, start_bounding_tetra3!_fill_kernel |
| `_build_sphere_plc3!` | 5234-5264 | 31 | 3-D mesher core: Input geometry | alloc 1, bcast 1, bool 1, call 15, kcall 1 | F2 D |  |  | build_sphere_plc3!_count_kernel, build_sphere_plc3!_fill_kernel |
| `_angle_score3` | 6098-6111 | 14 | 3-D mesher core: The 3-D mesh builder | alloc 1, bool 1, call 3 | F1 |  |  | angle_score3_count_kernel, angle_score3_fill_kernel |
| `_step_index` | 6557-6571 | 15 | builders, config check, periodicity: Step domain helpers | call 2 | F3 |  | yes | step_index_count_kernel, step_index_fill_kernel |
| `_compact_by_cells` | 6576-6613 | 38 | builders, config check, periodicity: Step domain helpers | alloc 1, call 12, idx 1 | F7 K |  | yes | compact_by_cells_count_kernel, compact_by_cells_fill_kernel |
| `_boundary_edge_flags` | 6617-6627 | 11 | builders, config check, periodicity: Step domain helpers | alloc 1, call 4, idx 1 | F2 |  | yes | boundary_edge_flags_count_kernel, boundary_edge_flags_fill_kernel |
| `_gridsplit_step` | 6693-6724 | 32 | builders, config check, periodicity: Builders | alloc 2, call 18, kcall 2 | F1 D |  | yes | gridsplit_step_count_kernel, gridsplit_step_fill_kernel |
| `_kuhn_step` | 6817-6841 | 25 | builders, config check, periodicity: Builders | alloc 2, call 11, kcall 1 | F1 D |  | yes | kuhn_step_count_kernel, kuhn_step_fill_kernel |
| `_vertex_parents` | 6980-6992 | 13 | builders, config check, periodicity: Hierarchy: nested refinement | alloc 1, call 2 | F2 |  |  | vertex_parents_count_kernel, vertex_parents_fill_kernel |
| `_cell_parents` | 6995-7001 | 7 | builders, config check, periodicity: Hierarchy: nested refinement | alloc 1, call 1 | F1 |  |  | cell_parents_count_kernel, cell_parents_fill_kernel |
| `_refine_mesh2` | 7008-7061 | 54 | builders, config check, periodicity: Hierarchy: nested refinement | alloc 3, call 20, kcall 4 | F2 |  |  | refine_mesh2_count_kernel, refine_mesh2_fill_kernel |
| `_bey_table` | 7070-7081 | 12 | builders, config check, periodicity: Hierarchy: nested refinement | alloc 1, call 1 | F1 |  |  | bey_table_count_kernel, bey_table_fill_kernel |
| `_boundary_face_marker3` | 7088-7116 | 29 | builders, config check, periodicity: Hierarchy: nested refinement | bool 4, call 2 | F2 |  |  | boundary_face_marker3_count_kernel, boundary_face_marker3_fill_kernel |
| `_refine_mesh3` | 7124-7192 | 69 | builders, config check, periodicity: Hierarchy: nested refinement | alloc 5, bool 1, call 35, idx 1, kcall 7 | F4 K |  |  | refine_mesh3_count_kernel, refine_mesh3_fill_kernel |
| `_enforce_periodicity_vertex_field` | 7481-7492 | 12 | builders, config check, periodicity: Periodicity | alloc 1, call 5 | F2 D |  |  | enforce_periodicity_vertex_field_count_kernel, enforce_periodicity_vertex_field_fill_kernel |

## Group C: keep on the CPU, look for batches (59)

| Function | Lines | N | Section | Violations | Properties | Share | deriv | Proposed kernel |
|---|---|---|---|---|---|---|---|---|
| `_build_tetra` | 6890-6940 | 51 | builders, config check, periodicity: Builders | alloc 1, bcast 1, bool 1, call 29 | F1 D P | 15.0 % |  | build_tetra_test_kernel (batch of tests) |
| `_triangulate_domain3` | 6285-6473 | 189 | 3-D mesher core: The 3-D mesh builder | alloc 4, bool 10, call 76, idx 1, kcall 7 | F8 W2 K | 15.0 % |  | triangulate_domain3_test_kernel (batch of tests) |
| `_cavity3!` | 4478-4571 | 94 | 3-D mesher core: Insertion of one vertex (Bowyer-Watson) | call 30, kcall 2, nest 3 | F9 W1 D P K | 9.7 % |  | cavity3!_test_kernel (batch of tests) |
| `_insphere_cell3` | 4263-4274 | 12 | 3-D mesher core: The mesher state | call 2 | D | 9.1 % |  | insphere_cell3_test_kernel (batch of tests) |
| `_build_triangle` | 6844-6887 | 44 | builders, config check, periodicity: Builders | alloc 1, bcast 1, bool 1, call 19 | F1 D P | 5.2 % |  | build_triangle_test_kernel (batch of tests) |
| `_triangulate_domain2` | 3792-4016 | 225 | 2-D mesher core: The 2-D mesh builder | alloc 4, bool 8, call 72, idx 1, kcall 15 | F19 W1 K | 5.2 % |  | triangulate_domain2_test_kernel (batch of tests) |
| `_process_subfacet3!` | 5580-5655 | 76 | 3-D mesher core: Splitting subfacets | bool 6, call 31, idx 1, kcall 1 | F2 D P S | 3.6 % |  | process_subfacet3!_test_kernel (batch of tests) |
| `_recover3!` | 5754-5768 | 15 | 3-D mesher core: Queues and checks | alloc 1, bool 2, call 7, idx 1 | W1 D | 3.1 % |  | recover3!_test_kernel (batch of tests) |
| `_run_boundary_queues3!` | 5689-5703 | 15 | 3-D mesher core: Queues and checks | call 7 | W1 D | 2.6 % |  | run_boundary_queues3!_test_kernel (batch of tests) |
| `_run_refinement3!` | 5707-5723 | 17 | 3-D mesher core: Queues and checks | call 10 | W1 D | 2.6 % |  | run_refinement3!_test_kernel (batch of tests) |
| `_run_refinement2!` | 3564-3578 | 15 | 2-D mesher core: Bad cells | call 7 | W1 D | 2.5 % |  | run_refinement2!_test_kernel (batch of tests) |
| `_locate3` | 4285-4318 | 34 | 3-D mesher core: Point location | bool 2, call 4 | F2 W1 D K | 1.4 % |  | locate3_test_kernel (batch of tests) |
| `_orient3d` | 2691-2707 | 17 | shared driver code: 3-D predicates | call 2 |  | 1.4 % |  | orient3d_test_kernel (batch of tests) |
| `_cavity2!` | 3160-3220 | 61 | 2-D mesher core: Insertion of one vertex (Bowyer-Watson) | call 15, kcall 1, nest 1 | F4 W1 D P K | 1.1 % |  | cavity2!_test_kernel (batch of tests) |
| `_incircle_cell2` | 3145-3148 | 4 | 2-D mesher core: Insertion of one vertex (Bowyer-Watson) | call 1 | D | 0.8 % |  | incircle_cell2_test_kernel (batch of tests) |
| `_incircle` | 2640-2658 | 19 | shared driver code: Exact predicates | call 2 |  | 0.8 % |  | incircle_test_kernel (batch of tests) |
| `_commit2!` | 3229-3283 | 55 | 2-D mesher core: Insertion of one vertex (Bowyer-Watson) | bool 1, call 6, idx 1, nest 1 | F5 D P | 0.8 % |  | commit2!_test_kernel (batch of tests) |
| `_scan3!` | 5323-5378 | 56 | 3-D mesher core: Scanning for work | bool 1, call 11, kcall 2 | F8 D K | 0.7 % |  | scan3!_test_kernel (batch of tests) |
| `_commit3!` | 4576-4625 | 50 | 3-D mesher core: Insertion of one vertex (Bowyer-Watson) | bool 1, call 12, idx 1, nest 1 | F4 D P | 0.7 % |  | commit3!_test_kernel (batch of tests) |
| `_bad_cells2!` | 3357-3370 | 14 | 2-D mesher core: Scan new cells for work | call 4, kcall 3 | F1 D K | 0.7 % |  | bad_cells2!_test_kernel (batch of tests) |
| `_scan_cells2!` | 3316-3353 | 38 | 2-D mesher core: Scan new cells for work | bool 1, call 5, kcall 1 | F4 D K | 0.5 % |  | scan_cells2!_test_kernel (batch of tests) |
| `_alloc_cell2!` | 3008-3033 | 26 | 2-D mesher core: The mesher state | call 8 | F1 D P | 0.3 % |  | alloc_cell2!_test_kernel (batch of tests) |
| `_bad_cells3!` | 5382-5395 | 14 | 3-D mesher core: Scanning for work | call 4, kcall 3 | F1 D K | 0.3 % |  | bad_cells3!_test_kernel (batch of tests) |
| `_xml_comment_safe` | 7839-7846 | 8 | package-free part: ends: Provenance | bool 1, call 3 | W1 | 0.3 % |  | xml_comment_safe_test_kernel (batch of tests) |
| `_mark_present3!` | 5728-5750 | 23 | 3-D mesher core: Queues and checks | call 5 | F2 D K | 0.3 % |  | mark_present3!_test_kernel (batch of tests) |
| `_star3!` | 4321-4343 | 23 | 3-D mesher core: Point location | call 4 | F1 W1 D P K | 0.3 % |  | star3!_test_kernel (batch of tests) |
| `_hash_link3!` | 4438-4459 | 22 | 3-D mesher core: Insertion of one vertex (Bowyer-Watson) | bool 1, call 2 | W1 D | 0.2 % |  | hash_link3!_test_kernel (batch of tests) |
| `_cell_neighbors3` | 6023-6046 | 24 | 3-D mesher core: The 3-D mesh builder | alloc 2, call 5, idx 1 | F1 W1 S K | 0.2 % |  | cell_neighbors3_test_kernel (batch of tests) |
| `_locate2` | 3072-3105 | 34 | 2-D mesher core: Point location | bool 2, call 2 | F2 W1 D K | 0.1 % |  | locate2_test_kernel (batch of tests) |
| `_insphere_fast` | 2739-2776 | 38 | shared driver code: 3-D predicates | call 1 |  | 0.1 % |  | insphere_fast_test_kernel (batch of tests) |
| `_orient2d` | 2607-2620 | 14 | shared driver code: Exact predicates | call 2 |  | 0.1 % |  | orient2d_test_kernel (batch of tests) |
| `_facet_insert3!` | 4903-4972 | 70 | 3-D mesher core: The facet layer | bool 1, call 18, idx 1, nest 1 | F7 W1 D P | 0.1 % |  | facet_insert3!_test_kernel (batch of tests) |
| `_process_segment2!` | 3455-3506 | 52 | 2-D mesher core: Segments | bool 1, call 16, kcall 1 | F1 D P S K | 0.1 % |  | process_segment2!_test_kernel (batch of tests) |
| `_process_segment3!` | 5518-5557 | 40 | 3-D mesher core: Splitting segments | bool 4, call 12 | F4 D P | 0.1 % |  | process_segment3!_test_kernel (batch of tests) |
| `_incircle_sf3` | 4710-4717 | 8 | 3-D mesher core: The facet layer | call 7 | D | 0.1 % |  | incircle_sf3_test_kernel (batch of tests) |
| `_alloc_cell3!` | 4208-4233 | 26 | 3-D mesher core: The mesher state | call 8 | F1 D P | 0.1 % |  | alloc_cell3!_test_kernel (batch of tests) |
| `_compact2` | 3631-3667 | 37 | 2-D mesher core: Output of the mesher | alloc 1, call 5, idx 1 | F6 D K | 0.1 % |  | compact2_test_kernel (batch of tests) |
| `_facet_locate3` | 4861-4897 | 37 | 3-D mesher core: The facet layer | bool 3, call 6 | F2 W1 D K | 0.1 % |  | facet_locate3_test_kernel (batch of tests) |
| `_queue_lost3!` | 5449-5459 | 11 | 3-D mesher core: Scanning for work | call 6 | F2 D P S | 0.0 % |  | queue_lost3!_test_kernel (batch of tests) |
| `_compact3` | 5925-5965 | 41 | 3-D mesher core: The 3-D mesh builder | alloc 1, call 6, idx 1 | F6 D K | 0.0 % |  | compact3_test_kernel (batch of tests) |
| `_find_edge2` | 3109-3127 | 19 | 2-D mesher core: Point location | bool 1 | W1 D | 0.0 % |  | find_edge2_test_kernel (batch of tests) |
| `_classify3!` | 5792-5815 | 24 | 3-D mesher core: Domain flags | bool 2, call 5 | F3 D P | 0.0 % |  | classify3!_test_kernel (batch of tests) |
| `_flood3!` | 5774-5787 | 14 | 3-D mesher core: Domain flags | call 4 | F1 W1 D P | 0.0 % |  | flood3!_test_kernel (batch of tests) |
| `_ring_interior3` | 4389-4420 | 32 | 3-D mesher core: Point location | bool 3, call 1 | F3 W1 D K | 0.0 % |  | ring_interior3_test_kernel (batch of tests) |
| `_hash_prepare3!` | 4425-4433 | 9 | 3-D mesher core: Insertion of one vertex (Bowyer-Watson) | call 1 | W1 D | 0.0 % |  | hash_prepare3!_test_kernel (batch of tests) |
| `_insphere` | 2781-2787 | 7 | shared driver code: 3-D predicates | call 2 |  |  |  | insphere_test_kernel (batch of tests) |
| `_run_segment_queue2!` | 3553-3561 | 9 | 2-D mesher core: Bad cells | call 4 | W1 D |  |  | run_segment_queue2!_test_kernel (batch of tests) |
| `_flood2!` | 3584-3597 | 14 | 2-D mesher core: Domain flags | call 3 | F1 W1 D P |  |  | flood2!_test_kernel (batch of tests) |
| `_classify_cells2!` | 3602-3625 | 24 | 2-D mesher core: Domain flags | bool 2, call 5 | F3 D P |  |  | classify_cells2!_test_kernel (batch of tests) |
| `_facet_build3!` | 4811-4851 | 41 | 3-D mesher core: The facet layer | bool 2, call 6, nest 2 | F5 D P |  |  | facet_build3!_test_kernel (batch of tests) |
| `_build_box_plc3!` | 5015-5095 | 81 | 3-D mesher core: Input geometry | alloc 3, bool 3, call 32, idx 1, kcall 2 | F8 D P K |  |  | build_box_plc3!_test_kernel (batch of tests) |
| `_build_step_plc3!` | 5132-5177 | 46 | 3-D mesher core: Input geometry | alloc 1, call 24, idx 1, nest 1 | F5 D P S |  |  | build_step_plc3!_test_kernel (batch of tests) |
| `_icosphere3` | 5181-5219 | 39 | 3-D mesher core: Input geometry | alloc 2, bool 1, call 16 | F4 D P |  |  | icosphere3_test_kernel (batch of tests) |
| `_sphere_level3` | 5224-5230 | 7 | 3-D mesher core: Input geometry | none | W1 |  |  | sphere_level3_test_kernel (batch of tests) |
| `_setup_periodic3!` | 5273-5315 | 43 | 3-D mesher core: Input geometry | call 10 | F3 D P |  |  | setup_periodic3!_test_kernel (batch of tests) |
| `_seg_encroached3` | 5399-5425 | 27 | 3-D mesher core: Scanning for work | bool 4, call 3, kcall 1 | F4 D K |  |  | seg_encroached3_test_kernel (batch of tests) |
| `_periodic_pairs` | 7402-7441 | 40 | builders, config check, periodicity: Periodicity | alloc 4, bool 4, call 29, idx 1, kw 1, nest 1 | F5 D P |  |  | periodic_pairs_test_kernel (batch of tests) |
| `_periodic_groups` | 7442-7464 | 23 | builders, config check, periodicity: Periodicity | alloc 1, call 10 | F2 W2 D P |  |  | periodic_groups_test_kernel (batch of tests) |
| `_all_periodic_pairs` | 7466-7479 | 14 | builders, config check, periodicity: Periodicity | alloc 1, call 13, idx 1 | F2 D P S |  |  | all_periodic_pairs_test_kernel (batch of tests) |

## Not a candidate (88)

| Function | Lines | N | Section | Violations | Properties | Share | deriv | Proposed kernel |
|---|---|---|---|---|---|---|---|---|
| `_write_level` | 7912-7997 | 86 | package-free part: ends: Entry point | alloc 3, bcast 1, bool 2, call 44, kcall 5 | F1 D IO | 74.9 % |  |  |
| `write_hdf5` | 7690-7779 | 90 | package-free part: ends: HDF5 and XDMF output | alloc 1, bcast 1, bool 1, call 78 | F4 D S IO | 62.1 % |  |  |
| `_write_ds` | 7508-7517 | 10 | package-free part: ends: HDF5 and XDMF output | bool 1, call 9 | IO | 18.7 % |  |  |
| `_dry3!` | 4630-4644 | 15 | 3-D mesher core: Insertion of one vertex (Bowyer-Watson) | call 7 | D P | 11.2 % |  |  |
| `_insphere_exact` | 2712-2734 | 23 | shared driver code: 3-D predicates | call 78 |  | 8.8 % |  |  |
| `_insert3!` | 4647-4651 | 5 | 3-D mesher core: Insertion of one vertex (Bowyer-Watson) | call 2 | D | 7.4 % |  |  |
| `_insert2!` | 3305-3309 | 5 | 2-D mesher core: Insertion of one vertex (Bowyer-Watson) | call 2 | D | 2.0 % |  |  |
| `_facet_vertex_apply3!` | 5564-5575 | 12 | 3-D mesher core: Splitting subfacets | call 9, idx 1 | D | 1.7 % |  |  |
| `_cell_quality` | 7658-7687 | 30 | package-free part: ends: HDF5 and XDMF output | alloc 3, call 24, kcall 4 | D | 1.5 % |  |  |
| `_o3v3` | 4257-4260 | 4 | 3-D mesher core: The mesher state | call 1 | D | 1.4 % |  |  |
| `_orient3d_exact` | 2677-2686 | 10 | shared driver code: 3-D predicates | call 24 |  | 1.4 % |  |  |
| `_dry_run2!` | 3289-3301 | 13 | 2-D mesher core: Insertion of one vertex (Bowyer-Watson) | call 6 | D P | 1.2 % |  |  |
| `_grid_edge_markers` | 6958-6965 | 8 | builders, config check, periodicity: Builders | call 1 |  | 0.8 % |  |  |
| `_incircle_exact` | 2623-2635 | 13 | shared driver code: Exact predicates | call 30 |  | 0.7 % |  |  |
| `write_xdmf` | 7782-7834 | 53 | package-free part: ends: HDF5 and XDMF output | bool 6, call 12 | IO | 0.6 % |  |  |
| `_append_provenance` | 7849-7858 | 10 | package-free part: ends: Provenance | call 12 | IO | 0.5 % |  |  |
| `_exp_diff` | 2583-2586 | 4 | shared driver code: Exact predicates | call 1 |  | 0.4 % |  |  |
| `_dihedral_stats3` | 5982-5990 | 9 | 3-D mesher core: The 3-D mesh builder | alloc 1, bool 2, call 10, kcall 1 |  | 0.3 % |  |  |
| `_max_ratio2` | 3771-3781 | 11 | 2-D mesher core: The 2-D mesh builder | alloc 3, call 11, kcall 2 |  | 0.3 % |  |  |
| `_ws3!` | 4172-4181 | 10 | 3-D mesher core: The mesher state | call 15 | D P | 0.3 % |  |  |
| `_build_kuhn` | 6780-6812 | 33 | builders, config check, periodicity: Builders | alloc 1, call 19, kcall 6 | D | 0.2 % | yes |  |
| `_seg_of_edge3` | 4381-4385 | 5 | 3-D mesher core: Point location | bool 1, call 1 | D | 0.2 % |  |  |
| `_cell_numbers3` | 5995-6010 | 16 | 3-D mesher core: The 3-D mesh builder | alloc 3, call 16, kcall 4 |  | 0.2 % |  |  |
| `_live_sf3` | 4246-4254 | 9 | 3-D mesher core: The mesher state | none | D | 0.2 % |  |  |
| `_grow_matrix` | 2811-2815 | 5 | shared driver code: Queue | alloc 1, call 3 |  | 0.2 % |  |  |
| `_two_sum` | 2522-2527 | 6 | shared driver code: Exact predicates | none |  | 0.1 % |  |  |
| `_orient2d_exact` | 2595-2603 | 9 | shared driver code: Exact predicates | call 8 |  | 0.1 % |  |  |
| `_o2f3` | 4702-4706 | 5 | 3-D mesher core: The facet layer | call 5 | D | 0.1 % |  |  |
| `_split_commit2!` | 3411-3426 | 16 | 2-D mesher core: Segments | call 9 | D | 0.0 % |  |  |
| `_mark_segment2!` | 3131-3140 | 10 | 2-D mesher core: Point location | bool 1, call 2 | D | 0.0 % |  |  |
| `_ws2!` | 2978-2987 | 10 | 2-D mesher core: The mesher state | call 13 | D P | 0.0 % |  |  |
| `_new_mesher3` | 4045-4141 | 97 | 3-D mesher core: The mesher state | alloc 3, bool 1, call 31 | D | 0.0 % |  |  |
| `_face3` | 4035-4040 | 6 | 3-D mesher core: The mesher state | none |  | 0.0 % |  |  |
| `_max_ratio3` | 5968-5977 | 10 | 3-D mesher core: The 3-D mesh builder | alloc 3, call 12, kcall 2 |  | 0.0 % |  |  |
| `_build_gridsplit` | 6658-6689 | 32 | builders, config check, periodicity: Builders | alloc 1, call 16, kcall 6 | D | 0.0 % | yes |  |
| `_two_prod` | 2530-2533 | 4 | shared driver code: Exact predicates | call 1 |  | 0.0 % |  |  |
| `_add_vertex2!` | 2990-3005 | 16 | 2-D mesher core: The mesher state | call 5, idx 1 | D P | 0.0 % |  |  |
| `_qpop!` | 2799-2808 | 10 | shared driver code: Queue | call 2, idx 1 | D P | 0.0 % |  |  |
| `_proj_u3` | 4689-4692 | 4 | 3-D mesher core: The facet layer | none | D | 0.0 % |  |  |
| `_new_sf3!` | 4747-4768 | 22 | 3-D mesher core: The facet layer | call 8 | D P | 0.0 % |  |  |
| `_log` | 216-219 | 4 | package-free part: begins | call 2 | IO | 0.0 % | yes |  |
| `_add_vertex3!` | 4184-4205 | 22 | 3-D mesher core: The mesher state | call 8 | D P | 0.0 % |  |  |
| `_face_key3` | 6014-6019 | 6 | 3-D mesher core: The 3-D mesh builder | none |  | 0.0 % |  |  |
| `_check_cell_orientation` | 6544-6550 | 7 | builders, config check, periodicity: Helpers of the structured builders | bool 2, call 3 |  | 0.0 % | yes |  |
| `_new_mesher2` | 2915-2974 | 60 | 2-D mesher core: The mesher state | alloc 3, bool 1, call 17 |  | 0.0 % |  |  |
| `_start_cell2` | 3397-3401 | 5 | 2-D mesher core: Segments | call 1 | D | 0.0 % |  |  |
| `_builder_result` | 6651-6656 | 6 | builders, config check, periodicity: Builders | none |  | 0.0 % | yes |  |
| `_g6` | 7650-7652 | 3 | package-free part: ends: HDF5 and XDMF output | call 2 |  | 0.0 % |  |  |
| `_hash_resize3!` | 4161-4169 | 9 | 3-D mesher core: The mesher state | alloc 1, call 4 | D | 0.0 % |  |  |
| `_add_segment3!` | 4773-4806 | 34 | 3-D mesher core: The facet layer | bool 3, call 5 | D P | 0.0 % |  |  |
| `_exp_sign` | 2589-2592 | 4 | shared driver code: Exact predicates | none |  |  |  |  |
| `_new_queue` | 2794-2796 | 3 | shared driver code: Queue | call 1 |  |  |  |  |
| `_add_segment2!` | 3036-3053 | 18 | 2-D mesher core: The mesher state | call 5 | D P |  |  |  |
| `_segment_encroached2` | 3376-3394 | 19 | 2-D mesher core: Segments | bool 1, call 4, idx 1, kcall 1 | D |  |  |  |
| `_pair_halves2!` | 3512-3524 | 13 | 2-D mesher core: Segments | call 2 | D |  |  |  |
| `_resolve_mesh_options2` | 3672-3698 | 27 | 2-D mesher core: Options and obstacles | call 25 | F1 D |  |  |  |
| `_validate_obstacles2` | 3703-3755 | 53 | 2-D mesher core: Options and obstacles | alloc 2, bcast 1, call 29 | F4 P |  |  |  |
| `_obstacle_record2` | 3758-3765 | 8 | 2-D mesher core: Options and obstacles | bcast 1, call 3 |  |  |  |  |
| `_quantize3` | 4150-4152 | 3 | 3-D mesher core: The mesher state | call 1 | D |  |  |  |
| `_quantize_point3` | 4155-4157 | 3 | 3-D mesher core: The mesher state | call 3 | D |  |  |  |
| `_proj_w3` | 4695-4698 | 4 | 3-D mesher core: The facet layer | none | D |  |  |  |
| `_near_line3` | 4725-4731 | 7 | 3-D mesher core: The facet layer | call 5 | D |  |  |  |
| `_add_facet3!` | 4734-4742 | 9 | 3-D mesher core: The facet layer | call 7 | D P |  |  |  |
| `_lattice_piece3` | 5100-5103 | 4 | 3-D mesher core: Input geometry | call 1 |  |  |  |  |
| `_step_lattice3` | 5109-5121 | 13 | 3-D mesher core: Input geometry | alloc 1, call 7 |  |  |  |  |
| `_sf_encroached3` | 5429-5444 | 16 | 3-D mesher core: Scanning for work | call 3, kcall 1 | D |  |  |  |
| `_segment_mid3` | 5464-5469 | 6 | 3-D mesher core: Splitting segments | call 2, kcall 1 | D |  |  |  |
| `_near_segment3` | 5472-5476 | 5 | 3-D mesher core: Splitting segments | call 1 | D |  |  |  |
| `_resolve_mesh_options3` | 5820-5851 | 32 | 3-D mesher core: Options and obstacles | call 29 | F1 D |  |  |  |
| `_validate_obstacles3` | 5856-5909 | 54 | 3-D mesher core: Options and obstacles | alloc 2, bcast 1, call 29 | F4 P |  |  |  |
| `_obstacle_record3` | 5912-5919 | 8 | 3-D mesher core: Options and obstacles | bcast 1, call 3 |  |  |  |  |
| `_diagonal_mode_2d` | 6482-6487 | 6 | builders, config check, periodicity: Helpers of the structured builders | call 1 |  |  | yes |  |
| `_diagonal_mode_3d` | 6489-6497 | 9 | builders, config check, periodicity: Helpers of the structured builders | call 1 |  |  | yes |  |
| `_axis_positions` | 6529-6542 | 14 | builders, config check, periodicity: Helpers of the structured builders | alloc 1, bool 1, call 7, kcall 2 | D |  | yes |  |
| `_build_mesh` | 6947-6955 | 9 | builders, config check, periodicity: Builders | call 3 | D |  |  |  |
| `_step_markers` | 7220-7222 | 3 | builders, config check, periodicity: Hierarchy: nested refinement | none |  |  |  |  |
| `_step_types` | 7225-7227 | 3 | builders, config check, periodicity: Hierarchy: nested refinement | none |  |  |  |  |
| `_resolve_step` | 7233-7250 | 18 | builders, config check, periodicity: Hierarchy: nested refinement | call 12 | F2 D |  |  |  |
| `_resolve_hierarchy_options` | 7255-7274 | 20 | builders, config check, periodicity: Hierarchy: nested refinement | call 21 | F1 D |  |  |  |
| `_mesh_type_list` | 7283-7285 | 3 | builders, config check, periodicity: Config check | call 2 |  |  |  |  |
| `_check_config` | 7287-7386 | 100 | builders, config check, periodicity: Config check | alloc 1, bcast 1, bool 5, call 63 | F3 D |  |  |  |
| `load_config` | 7501-7503 | 3 | package-free part: ends: Configuration | call 1 |  |  |  |  |
| `_read_ds` | 7521-7524 | 4 | package-free part: ends: HDF5 and XDMF output | call 4 | IO |  |  |  |
| `load_mesh` | 7545-7609 | 65 | package-free part: ends: HDF5 and XDMF output | alloc 2, bcast 1, bool 3, call 56 | F3 D P IO |  |  |  |
| `load_hierarchy` | 7615-7633 | 19 | package-free part: ends: HDF5 and XDMF output | bool 1, call 10 | F1 D P |  |  |  |
| `_h5_mesh_type` | 7638-7641 | 4 | package-free part: ends: HDF5 and XDMF output | none |  |  |  |  |
| `_xdmf_grid_name` | 7645-7647 | 3 | package-free part: ends: HDF5 and XDMF output | none |  |  |  |  |
| `_write_hierarchy` | 7868-7901 | 34 | package-free part: ends: Entry point | alloc 1, bool 4, call 17 | F1 D IO |  |  |  |

