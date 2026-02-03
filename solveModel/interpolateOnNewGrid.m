function newValues = interpolateOnNewGrid(values,OldGrid,NewGrid)

OldCellGrid = {OldGrid.K,OldGrid.B,OldGrid.M,OldGrid.A_P};
NewCellGrid = {NewGrid.K,NewGrid.B,NewGrid.M,NewGrid.A_P};

nd_values = reshape(values,OldGrid.Size.K,OldGrid.Size.B,OldGrid.Size.M,OldGrid.Size.A_P);

int = griddedInterpolant(OldCellGrid,nd_values);

newValues = vec(int(NewCellGrid));