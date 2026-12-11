clear all;
clc;
clear vars;
%add phasor notation in degrees using <
%----------------------Data storage and simplification---------------------
function [struct] = structbuilder() %fields for each struct
    struct.type = ''; %exponential or rectangular
    struct.imag = 0; %imaginary
    struct.real = 0; %real
    struct.theta = 0; %angle of exponential form
    struct.mag = 0; %magnitude of exponential form
    struct.priority = 0;
    struct.sub = false;
end
function [struct] = genstruct(real,imag,mag,theta,type)
    struct.type = type; %exponential or rectangular
    struct.imag = imag; %imaginary
    struct.real = real; %real
    struct.theta = theta; %angle of exponential form
    struct.mag = mag; %magnitude of exponential form
    struct.priority = 0;
    struct.sub = false;
end
    
function[matrixdata] = adjust(matrixdata,prow, pcolumn)
    pivot = matrixdata(prow,pcolumn);
    increment = 1;
    while prow+increment <= size(matrixdata,1)
        valbelow = matrixdata(prow+increment,pcolumn); %value under the pivot keeps going down
        if pivot.mag == 0 && pivot.theta == 0 % if pivot is zero swap, reassign pivot, but don't increment
            for y = 1:1:size(matrixdata,2)
                holdvalue = matrixdata(prow,y); % holds the value of pivot row
                matrixdata(prow,y) = matrixdata(prow+1,y); % replaces pivot row by the next
                matrixdata(prow+1,y) = holdvalue; %next row = pivot row
            end
            pivot = matrixdata(prow,pcolumn);%new pivot
        else
            factorof = simplify('/',valbelow,pivot);
            for i = 1:1:size(matrixdata,2)
                matrixs = sprintf('%.15fe^(%.15fj)-(%.15fe^(%.15fj)*%.15fe^(%.15fj)',matrixdata(prow+increment,i).mag,matrixdata(prow+increment,i).theta,factorof.mag,factorof.theta,matrixdata(prow,i).mag,matrixdata(prow,i).theta);%subtract pivotrow*factorof from the next row    
                matrixdata(prow+increment,i) = supersimplify(matrixs,'e');
            end
            increment = increment+1;
        end
    end
end
function [matrix,column] = findvalues(string, matrix,row) % goes through the row string and assigns each to their respected indexes inside of matrix data
    currentval = "";
    column = 1;
    for y = 1:1:strlength(string)
        if strcmp(string(y),',')
            matrix(row,column) = supersimplify(char(currentval),'e'); %sets the simplified value of the substring into the matrix in exponential form
            currentval = "";
            column = column +1;
        else
            currentval =  currentval + string(y);
        end
    end
    matrix(row,column) = supersimplify(char(currentval),'e');
end
function [struct2] = substruct(struct1,struct2)%use for gaussian elimination
    if ~strcmp(struct1.type, 'rectangular')
        struct1=convert(struct1);
    end

    if ~strcmp(struct2.type,'rectangular')
        struct2=convert(struct2);
    end
    struct2.real=struct1.real-struct2.real;
    struct2.imag=struct1.imag-struct2.imag;
    struct2=convert(struct2);%return in exponential
end
function[structtwo] = simplify(operator, struct, structtwo) %handles solving
    rectops = ['n','l','t','s','c','<','+','-']; %these operators need structtwo in rectangular form
    if contains(rectops,operator) 
        structtwo=convert(structtwo,'rectangular'); %structtwo goes into rectangular form
    else
        structtwo=convert(structtwo,'exponential'); %structtwo goes into exponential form
    end
    struct = convert(struct,'exponential'); %everything but adding and subtraction uses struct in exponential form
    holdreal = structtwo.real; %temp var for structtwo real component
    holdmag = struct;
    if strcmp(operator,'S') || strcmp(operator,'C') %arcsin and arccos   %test: 4arcsin(pi/3)
        struct = simplify('*',structtwo,structtwo); %z^2
        struct = substruct(genstruct(1,0,0,0,'rectangular'),struct); %1-z^2
        struct = simplify('√',genstruct(0,0,2,0,'exponential'),struct); %√(1-z^2)
        insidelog = simplify('*',genstruct(0,1,0,0,'rectangular'),structtwo);% i*z
        struct = simplify('+',insidelog,struct); %i*z+√(1-z^2)
        struct = simplify('n',genstruct(0,-1,0,0,'rectangular'),struct); %-i*log(i*z+√(1-z^2))
        if strcmp(operator,'C') %arccos builds off of arcsin => pi/2 - arcsin
            struct = substruct(genstruct(pi/2,0,0,0,'rectangular'),struct);
        end
        structtwo = simplify('*',holdmag,struct); %multiply everything be leading value
    elseif strcmp(operator, '√') %square root
        if struct.mag <2
            struct.mag=2;
        end
        structtwo.imag = sin(structtwo.theta/struct.mag)*nthroot(structtwo.mag,struct.mag);
        structtwo.real = cos(structtwo.theta/struct.mag)*nthroot(structtwo.mag,struct.mag);
        structtwo.type = 'rectangular';
    elseif strcmp(operator,'l') || strcmp(operator,'n') %log
        logbase = 10; %set base to 10
        if strcmp(operator,'n')
            logbase = exp(1); %set base to e^1
        end
        structtwo.real = 0.5*log((structtwo.real)^2+(structtwo.imag)^2)/log(logbase);
        structtwo.imag = atan2(structtwo.imag,holdreal)/log(logbase);
        structtwo.type = 'rectangular';
        structtwo = simplify('*',struct,structtwo); %multiply by the value preceding the log
    elseif strcmp(operator,'t')%tangent
        structtwo.real=sin(2*structtwo.real)/(cos(2*structtwo.real)+cosh(2*structtwo.imag));
        structtwo.imag=sinh(2*structtwo.imag)/(cos(2*holdreal)+cosh(2*structtwo.imag));
        structtwo.type = 'rectangular';
        structtwo=simplify('*',struct,structtwo);
    elseif strcmp(operator,'s')%sin
        structtwo.real = sin(structtwo.real)*cosh(structtwo.imag);
        structtwo.imag = cos(holdreal)*sinh(structtwo.imag);
        structtwo = simplify('*',struct,structtwo);
    elseif strcmp(operator,'c')%cos
        structtwo.real = cos(structtwo.real)*cosh(structtwo.imag);
        structtwo.imag = -1*sin(holdreal)*sinh(structtwo.imag);
        structtwo = simplify('*',struct,structtwo);
    elseif strcmp(operator,'<')%phasor notation
        structtwo.theta = structtwo.real*pi/180;% setting angle to radians
        structtwo.mag = struct.mag; %magnitude will be collected as mag in the data collection phase
        structtwo.type = 'exponential'; 
    elseif strcmp(operator,'|')
        denominator=simplify('+',struct,structtwo); %denominator of parallel formula
        numerator=simplify('*',struct,structtwo);
        structtwo=simplify('/',numerator,denominator);
    elseif strcmp(operator, '*') || strcmp(operator, '/')
        if strcmp(operator,'*') %multiplication
            structtwo.theta = struct.theta + structtwo.theta;
            structtwo.mag = struct.mag * structtwo.mag;
        else %division
            structtwo.theta = struct.theta - structtwo.theta;
            structtwo.mag = struct.mag / structtwo.mag;
        end
    else %adding and subtracting
        struct = convert(struct,'rectangular');
        if strcmp(operator, '+') %adding
            structtwo.real = struct.real + structtwo.real;
        else
            if struct.sub == 0 %Adding based on outside parenthesis sign
                structtwo.real = struct.real + structtwo.real;
            else
                structtwo.real = struct.real - structtwo.real;
            end
        end
    end
    if struct.sub == 0
        structtwo.imag = struct.imag + structtwo.imag; %if the negative is not followed by parenthesis
    else
        structtwo.imag = struct.imag - structtwo.imag;
    end
end
function [struct] = convert(struct, desiredtype) %beginning of the function junction 
    arguments
        struct = structbuilder()
        desiredtype = "not specified"
    end
    if (strcmp(struct.type,  'rectangular') && ~strcmp(desiredtype,'rectangular')) || strcmp(desiredtype,'exponential') %runs only if the user wanted it to or the user didn't and it was previously the other type
        if strcmp(struct.type,'rectangular')
            struct.theta = atan2(struct.imag, struct.real); %auto arranges quadrants and handles division by zero
            struct.mag = sqrt(struct.real^2+struct.imag^2);
            struct.real = 0;
            struct.imag = 0;
            struct.type = 'exponential'; 
        end
    else
        if strcmp(struct.type,'exponential') %if I specify for the struct to be a certain type I don't want it to run if its already that type
            struct.real = struct.mag*cos(struct.theta); %reassigning magnitude to real component
            struct.imag = struct.mag*sin(struct.theta); %reassigning magnitude to imaginary component
            struct.mag = 0;
            struct.theta = 0;
            struct.type = 'rectangular';
        end
    end  

    
    if abs(struct.real) < 0.000000001 %filter out rounding errors in conversions
        struct.real = 0;
    elseif abs(struct.imag) < 0.000000001
        struct.imag = 0;
    end
end
function[outputstruct] = supersimplify(equation,usertype)
    function [costring, coefficientside] = search(direction, string, startingindex) %searches ahead or behind to store the coefficient
        sign = ""; % determine the sign in front
        costring = "";
       
        if direction == '-'
            increment = -1; %if moving left start at the index before j
        else
            increment = 1;%if moving right start at the index after j
        end
        startingindex = startingindex + increment; %move off of j or e or operators in corresponding direction
        while string(startingindex) == ')'
            startingindex= startingindex + increment; %shifts infinitely until it no longer starts at ')' this is for real searching
        end
        if direction == '+' && startingindex ~= 2 % if the negative is on the other side add it into the right coef
            if string(startingindex - 2) == '-'
                sign = '-';
            end
        end
        while string(startingindex) ~= '+' && string(startingindex) ~= '*' && string(startingindex) ~= '-' && string(startingindex) ~= '/' && string(startingindex) ~= '^' && string(startingindex)~= '(' && string(startingindex) ~= ')' && ~isletter(string(startingindex)) && string(startingindex) ~= '|' && string(startingindex) ~= '<' && string(startingindex) ~= '√'%find the coefficient
            if direction == '-'
                costring = string(startingindex)+ costring; %dynamic string collection
            else
                costring = costring + (string(startingindex)); %store in the positive direction
            end
            if startingindex~=1 && startingindex ~=strlength(string) %no index out of bound errors
                startingindex = startingindex + increment;
            else
                break
            end
        end
        if direction == '-' && string(startingindex) == '-' %only add a negative if its in front of the value
            sign = '-';
        end
        if strcmp(costring, '') %empty coefficient edge case
            costring = costring + '1';
            coefficientside = '-';
        else      
            coefficientside = "+";
        end
        costring = str2double(sign+costring); %combine the sign and the value into a double
    end
       
    function[struct] = findco(struct,string,startindex,type)%look left and right
            if startindex == 1
               [struct.(type)] = search('+',string,startindex); %struct.specifiedType will become the value of search in the specified direction
                    
            elseif startindex == strlength(string)
                [struct.(type)] = search('-',string,startindex);
            else
                [struct.(type), codirection] = search('+',string,startindex); %return value from the left or right
                if strcmp(codirection,'-') && struct.(type) ~= -1 %struct.type will only be negative if there was a negative side on the left meaning no coefficient besides -1
                    [struct.(type)] = search('-',string,startindex);
                end
            end
    end
    exponential = false; %state flag for exponential
    if strcmpi(usertype,'r') %case insensitive shorthand for both forms
        usertype = 'rectangular';
    elseif strcmpi(usertype, 'e')
        usertype = 'exponential';
    end
    equation = strrep(equation,' ','');
    if strcmp(equation(1), '-') %appended to beginning of string to handle unary inputs
        equation = insertBefore(equation,1,'0j');
    end
    replaceables = ["arccos","arcsin","(-","cos","sin","tan","log","ln","pi"]; %how the user might type it
    replacees = ["C","S","(0-","c","s","t","l","n",num2str(pi,16)];
    for replace = 1:1:length(replaceables)
        equation = strrep(equation,replaceables(replace),replacees(replace));
    end
    equation = char(equation);%convert back to character vector
    if strcmp(equation(1),'s') || strcmp(equation(1),'c') || strcmp(equation(1),'t') || strcmp(equation(1),'√') || strcmp(equation(1),'S') || strcmp(equation(1),'C')%handles edges case with sin, cos, tan
        equation = insertBefore(equation,1,'1');
    end
    fprintf('equation is: \n')
    disp(equation)
    positions = []; %position within the string
    structinposition = []; % label of structure at that position
    operators = strings(0); %returns the operators between the values
    substring = "";
    structcount = 1;
    priority = 0; %keeps track of values inside of parenthesis
    struct(structcount) = structbuilder();

    elist = strfind(equation, 'e'); %All indexes of e
    jlist = strfind(equation, 'j');% All indexes of j
    function[position] = findposition(list, i) %goes backwards through the index string until it finds a value at an index before the operator
        for y = length(list):-1:1
            if list(y) < i
                position = list(y);
                break
            end
        end
    end
    function[substring,structinposition,positions,operators] = modplacements(list,i,structinposition,positions,operators,structcount, equation) %adjust all of the position arrays for Structs and operators in the equation string
        structinposition(structcount) = structcount;
        positions(structcount) = findposition(list,i);
        if i ~= strlength(equation)
            operators(end+1) = equation(i);
        end
        substring =""; % reset substring
    end
    equation = append(equation,'+'); %helps the loop create a substring for the last term
    for i = 1:1:strlength(equation) %big loop collects all data filln up structs
        if equation(i) == '(' && exponential == false %tracks
            priority = priority +1;
        end
        if equation(i) == "/" && exponential == true || equation(i) == "*" && exponential == true
            leftside = search("-",equation,i); %find the left of the operator
            rightside = search("+",equation,i);%find the value right of the operator
            if equation(i) == "/" %divide
                struct(structcount).theta = leftside/rightside;
            elseif equation(i) == "*" %multiply
                struct(structcount).theta = leftside*rightside;
            end
        elseif equation(i) ~= "+" && equation(i) ~= "-" && equation(i) ~= "*" && equation(i) ~= "/" && equation(i) ~= "<" && equation(i) ~= "|"&& ~contains(equation(i),replacees)&& equation(i)~="√" % add the character to the substring
            substring = substring + equation(i);
            if equation(i) == 'e' %flip on the exponential boolean
                exponential = true;
            elseif equation(i) == ")"
                if exponential ~= true
                    priority = priority-1; %last value inside parenthesis or not inside parenthesis
                end
                exponential = false; %flip it off
            end
        elseif equation(i) == "-" && i == 1
            substring = "-" + substring;
        elseif  equation(i) == '-' && exponential == true
            substring = substring + '-';
            continue
        else
            if i ~= strlength(equation) && strcmp(equation(i),'-')
                if strcmp(equation(i+1),'(')
                    
                    struct(structcount).sub = true; %helps clear up an error with subtracting an expression in parenthesis
                end
            end
            struct(structcount).priority = priority; %assign each struct priority based on parenthesis
            if contains(substring, 'e') % collect the magnitude and theta
                struct(structcount+1) = structbuilder();
                if struct(structcount).theta == 0
                    struct(structcount) = findco(struct(structcount), equation, findposition(jlist,i),"theta");
                end
                struct(structcount).type = 'exponential';
                [substring,structinposition,positions,operators]=modplacements(elist,i,structinposition,positions,operators,structcount,equation);
                struct(structcount) = findco(struct(structcount), equation, findposition(elist,i),"mag");
                structcount = structcount +1;
            elseif contains(substring, 'j') % collect the imaginary component
                struct(structcount).type = 'rectangular';
                [substring,structinposition,positions,operators]=modplacements(jlist,i,structinposition,positions,operators,structcount,equation);
                struct(structcount) =findco(struct(structcount),equation, findposition(jlist,i),"imag");
                struct(structcount) = convert(struct(structcount));
                structcount = structcount +1;
                struct(structcount) = structbuilder();
            else % collect the real component
                struct(structcount+1) = structbuilder();
                struct(structcount).type = 'rectangular';
                struct(structcount).real = search('-', equation,i);
                struct(structcount) = convert(struct(structcount));
                substring = "";
                structinposition(structcount) = structcount;
                if i ~= strlength(equation)
                    operators(end+1) = equation(i);
                end
                structcount=structcount+1;
            end
        end
    end
    oper = ['C','S','t','√','n','l','s','c','<','|','/','*','+','-']; %searches the first two indexes then uses the last two in the second loop
    currentpriority = 0; % maximum priority eventually moves down to 0
    for i = 1:1:structcount-1
        if struct(i).priority >  currentpriority
            currentpriority = struct(i).priority;
        end
    end
    w=1;
    while length(structinposition) > 1 % continues until completely simplified
        for k = 1:2:13    % once loop is finished it has checked for each operator for every index of structinposition(move the bounds up 2 for each pair of operators)
            while w <= length(structinposition)-1 %goes through each struct
                if struct(w).priority == currentpriority &&( strcmp(oper(k),operators(w)) || strcmp(oper(k+1), operators(w)))%triggers when equal to one of two current indexes of oper                
                    struct(w+1) = simplify(operators(w),struct(w),struct(w+1)); %second struct now inherits the new evaluated properties
                    struct(w) = []; %clear old struct
                    operators(w) = []; %eliminate operator to avoid double counting
                    structinposition(w) = []; %eliminate placement of struct in the position array
                    w=w-1; % w needs to align with the shift
                end
                w=w+1; 
            
            end
            w=1; % w needs to reset for x iteration of while loop
        end
        currentpriority = currentpriority -1; % reduces current priority by one
    end
    struct(1).priority = 0;
    if ~strcmp(struct(1).type, usertype)
        struct(1) = convert(struct(1));
    end
    outputstruct = struct(1);
end
%------------------------------------MatrixMode----------------------------
calcmode = input('Expression solver, or Matrix Solver?(e/m): ','s');
if strcmp(calcmode,'m')
    
    matrixdata = repmat(structbuilder(),8,8); % 8*8 struct matrix
    columncount = 0;
    fprintf('Input the coefficients for each variable then the equivalent value all seperated by commas \n')
    variablenames = input('Insert variable names in order of column: ','s'); %breaks down the corresponding variables to each column of the matrix
    variablearray = ["","",""];
    variablestring = "";
    countindex = 1;
    for q = 1:1:strlength(variablenames)
        if strcmp(variablenames(q), ',')
            variablearray(countindex) = variablestring;
            variablestring ="";
            countindex=countindex+1;
        else
            variablestring = variablestring + variablenames(q);
        end
    end
    variablearray(countindex) = variablestring;
    for p = 1:1:8 %maximum of 8 input
        row = input('enter the row seperated by commas: ','s');
        if strcmp(row,'0')
            if p < 2 %tried making a small matrix, needs a 2*2 or 3*3
                error('Matrix must be a 2*2')
            else
                break
            end
        end
        [matrixdata, column] = findvalues(row,matrixdata,p);
        if column > columncount
            columncount = column;
        end
        if p >= columncount
            error('incorrect matrix sizing')
        end
    end
    if columncount <= 2 || columncount >9
        error('Incorrect matrix size!')
    end
    matrixdata = matrixdata(1:columncount-1,1:columncount); %trim the matrix to the correct size

%--------------------------Gaussian Elimination----------------------------

    for ge = 1:1:size(matrixdata,1)-1 %uses the adjust function to create our triangle matrix
        matrixdata = adjust(matrixdata,ge,ge);
    end
    variablevalues=repmat(structbuilder(),1,8); %array of 8 structs/ capacity for 8 variables
    firstval = simplify('/',matrixdata(end,end),matrixdata(end,end-1));
    variablevalues(1) = firstval;
    tempvar=structbuilder();  
    for sge = size(matrixdata,1)-1:-1:1 %find the values of the rest of the variables
        variablevalues(size(matrixdata,2)-sge) = matrixdata(sge,end);
        for yug = sge+1:1:size(matrixdata,2)-1 % iterate over each value after the pivot
            tempvar = simplify('*',variablevalues(size(matrixdata,2)-yug),matrixdata(sge,yug));
            variablevalues(size(matrixdata,2)-sge) = substruct(variablevalues(size(matrixdata,2)-sge),tempvar);
        end
        variablevalues(size(matrixdata,2)-sge) = simplify('/',variablevalues(size(matrixdata,2)-sge),matrixdata(sge,sge));
    end
    for a = 1:1:columncount-1
        fprintf('%s has a magnitude of %g and a theta of %g\n',variablearray(a),variablevalues(size(matrixdata,2)-a).mag, variablevalues(size(matrixdata,2)-a).theta)
    end
else
    userequation= input('Type an equation!: ','s');
    answeroutput = supersimplify(userequation,'e');
    if answeroutput.mag < 1e-12
        answeroutput.mag=0;
    end
    disp(answeroutput)
end